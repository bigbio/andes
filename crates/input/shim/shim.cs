using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.IO;
using System.Runtime.InteropServices;
using System.Text;
using System.Threading;

using ThermoFisher.CommonCore.Data.Business;
using ThermoFisher.CommonCore.Data.FilterEnums;
using ThermoFisher.CommonCore.Data.Interfaces;
using ThermoFisher.CommonCore.RandomAccessReaderPlugin;
using ThermoFisher.CommonCore.RawFileReader;

namespace AndesThermo
{
    /// <summary>
    /// What <see cref="Reader.ReadScans"/> writes besides each scan's metadata.
    /// </summary>
    [Flags]
    public enum ReadFlags
    {
        None = 0,
        /// <summary>The peaks of MS1 scans.</summary>
        PeaksMs1 = 1,
        /// <summary>The peaks of MS2 and higher scans.</summary>
        PeaksMsn = 2,
        /// <summary>The trailer entries andes reads by label, for MS2 and higher scans.</summary>
        Trailers = 4,
        /// <summary>The centroid masses and noise of MS2 and higher scans.</summary>
        Noise = 8,
        /// <summary>Centroid peaks for profile scans, instead of the profile points.</summary>
        Centroid = 16,
        /// <summary>The scan filter text, for checks only: it is slow when files are read in parallel.</summary>
        FilterText = 32,
    }

    /// <summary>
    /// A growable little-endian byte buffer: the scan records handed to Rust.
    /// </summary>
    public sealed class Buffer
    {
        byte[] data = new byte[1 << 16];
        int length;

        public int Length => length;

        /// <summary>
        /// Makes room for <paramref name="more"/> bytes, at least doubling the array up to the
        /// longest one .NET allows; a buffer past that is an error.
        /// </summary>
        void Reserve(int more)
        {
            long needed = (long)length + more;
            if (needed <= data.Length)
            {
                return;
            }
            if (needed > Array.MaxLength)
            {
                throw new InvalidOperationException($"the scans read at once need more than {Array.MaxLength} bytes");
            }
            long size = Math.Min(Math.Max(needed, 2L * data.Length), Array.MaxLength);
            Array.Resize(ref data, (int)size);
        }

        public void Truncate(int to) => length = to;

        public void Byte(byte v)
        {
            Reserve(1);
            data[length++] = v;
        }

        public void Bool(bool v) => Byte(v ? (byte)1 : (byte)0);

        public void Int(int v)
        {
            Reserve(4);
            BitConverter.TryWriteBytes(new Span<byte>(data, length, 4), v);
            length += 4;
        }

        public void Float(float v)
        {
            Reserve(4);
            BitConverter.TryWriteBytes(new Span<byte>(data, length, 4), v);
            length += 4;
        }

        public void Double(double v)
        {
            Reserve(8);
            BitConverter.TryWriteBytes(new Span<byte>(data, length, 8), v);
            length += 8;
        }

        public void Text(string v)
        {
            var bytes = Encoding.UTF8.GetBytes(v ?? "");
            Int(bytes.Length);
            Reserve(bytes.Length);
            Array.Copy(bytes, 0, data, length, bytes.Length);
            length += bytes.Length;
        }

        /// <summary>Copies the buffer into native memory that Rust frees with <c>Free</c>.</summary>
        public unsafe byte* ToNative()
        {
            byte* p = (byte*)NativeMemory.Alloc((nuint)Math.Max(length, 1));
            Marshal.Copy(data, 0, (IntPtr)p, length);
            return p;
        }
    }

    /// <summary>
    /// One open .raw file: a Thermo thread manager, from which every block read takes its own
    /// accessor, and the trailer header table.
    /// </summary>
    public sealed class Reader : IDisposable
    {
        public const int Ok = 0;
        public const int FileNotFound = 1;
        public const int InvalidFormat = 2;
        public const int Error = 999;

        public readonly string Path;
        public readonly int Status;
        public string Message = "";
        public int Count;

        IRawFileThreadManager manager;
        readonly Dictionary<string, int> trailerMap = new Dictionary<string, int>();
        HeaderItem[] headers = Array.Empty<HeaderItem>();

        public Reader(string path)
        {
            Path = path;
            try
            {
                Status = Configure();
            }
            catch (Exception e)
            {
                Message = e.Message;
                Status = Error;
            }
        }

        int Configure()
        {
            if (!File.Exists(Path))
            {
                return FileNotFound;
            }
            manager = RawFileReaderAdapter.RandomAccessThreadedFileFactory(Path, RandomAccessFileManager.Instance);
            var accessor = manager.CreateThreadAccessor();
            if (accessor.IsError)
            {
                Message = FileErrorMessage(accessor);
                return InvalidFormat;
            }
            accessor.SelectInstrument(Device.MS, 1);
            var items = accessor.GetTrailerExtraHeaderInformation();
            for (var i = 0; i < items.Length; i++)
            {
                trailerMap[items[i].Label.TrimEnd(':')] = i;
            }
            headers = items;
            accessor.IncludeReferenceAndExceptionData = true;
            Count = accessor.RunHeaderEx.SpectraCount;
            return Ok;
        }

        static string FileErrorMessage(IRawDataPlus accessor)
        {
            string text = "";
            if (accessor.IsError)
            {
                if (accessor.FileError.HasError)
                {
                    text += accessor.FileError.ErrorMessage + "\n";
                }
                if (accessor.FileError.HasWarning)
                {
                    text += accessor.FileError.WarningMessage + "\n";
                }
            }
            return text;
        }

        public void Dispose()
        {
            manager?.Dispose();
            manager = null;
        }

        IRawDataPlus Accessor()
        {
            var accessor = manager.CreateThreadAccessor();
            accessor.SelectInstrument(Device.MS, 1);
            accessor.IncludeReferenceAndExceptionData = true;
            return accessor;
        }

        static readonly Dictionary<MSOrderType, short> MSLevelMap = new Dictionary<MSOrderType, short>()
        {
            {MSOrderType.Ms, 1},
            {MSOrderType.Ms2, 2},
            {MSOrderType.Ms3, 3},
            {MSOrderType.Ms4, 4},
            {MSOrderType.Ms5, 5},
            {MSOrderType.Ms6, 6},
            {MSOrderType.Ms7, 7},
            {MSOrderType.Ms8, 8},
            {MSOrderType.Ms9, 9},
            {MSOrderType.Ms10, 10},
            {MSOrderType.Ng, 2},
            {MSOrderType.Nl, 2},
            {MSOrderType.Par, 2},
        };

        static short MSLevelFromFilter(IScanFilter filter)
        {
            return MSLevelMap.TryGetValue(filter.MSOrder, out var level) ? level : (short)1;
        }

        /// <summary>
        /// Dissociation codes, as the Rust side reads them: Unknown 0, CID 1, HCD 2, ETD 4,
        /// ECD 8, NETD 16, PTD 32, MPD 64.
        /// </summary>
        static readonly Dictionary<ActivationType, byte> DissociationMap = new Dictionary<ActivationType, byte>()
        {
            {ActivationType.CollisionInducedDissociation, 1},
            {ActivationType.ElectronCaptureDissociation, 8},
            {ActivationType.ElectronTransferDissociation, 4},
            {ActivationType.HigherEnergyCollisionalDissociation, 2},
            {ActivationType.NegativeElectronTransferDissociation, 16},
            {ActivationType.MultiPhotonDissociation, 64},
            {ActivationType.ProtonTransferReaction, 32},
        };

        /// <summary>
        /// Mass analyser codes: Unknown 0, ITMS 1, SQMS 3, TOFMS 4, FTMS 5, Sector 6, ASTMS 7.
        /// </summary>
        static byte AnalyzerCode(MassAnalyzerType analyzer)
        {
            switch (analyzer)
            {
                case MassAnalyzerType.MassAnalyzerASTMS: return 7;
                case MassAnalyzerType.MassAnalyzerFTMS: return 5;
                case MassAnalyzerType.MassAnalyzerTOFMS: return 4;
                case MassAnalyzerType.MassAnalyzerITMS: return 1;
                case MassAnalyzerType.MassAnalyzerSQMS: return 3;
                case MassAnalyzerType.MassAnalyzerSector: return 6;
                default: return 0;
            }
        }

        /// <summary>
        /// The documented <c>ActivationType</c> members, coded for the Rust side
        /// (<c>src/thermo/filter.rs</c>): other 0, then each member below in order from 1.
        /// </summary>
        static byte ActivationCode(ActivationType activation)
        {
            switch (activation)
            {
                case ActivationType.CollisionInducedDissociation: return 1;
                case ActivationType.MultiPhotonDissociation: return 2;
                case ActivationType.ElectronCaptureDissociation: return 3;
                case ActivationType.PQD: return 4;
                case ActivationType.ElectronTransferDissociation: return 5;
                case ActivationType.HigherEnergyCollisionalDissociation: return 6;
                case ActivationType.Any: return 7;
                case ActivationType.SAactivation: return 8;
                case ActivationType.ProtonTransferReaction: return 9;
                case ActivationType.NegativeElectronTransferDissociation: return 10;
                case ActivationType.NegativeProtonTransferReaction: return 11;
                case ActivationType.UltraVioletPhotoDissociation: return 12;
                case ActivationType.ElectronInducedDissociation: return 13;
                case ActivationType.ElectronEnergy: return 14;
                case ActivationType.Infrared: return 15;
                default: return 0;
            }
        }

        /// <summary>
        /// The documented <c>MSOrderType</c> members, coded for the Rust side: other 0,
        /// <c>Ms</c> 1, <c>Ms2</c> 2 to <c>Ms10</c> 10, <c>Ng</c> 11, <c>Nl</c> 12, <c>Par</c> 13,
        /// <c>Any</c> 14.
        /// </summary>
        static byte OrderCode(MSOrderType order)
        {
            switch (order)
            {
                case MSOrderType.Ms: return 1;
                case MSOrderType.Ms2: return 2;
                case MSOrderType.Ms3: return 3;
                case MSOrderType.Ms4: return 4;
                case MSOrderType.Ms5: return 5;
                case MSOrderType.Ms6: return 6;
                case MSOrderType.Ms7: return 7;
                case MSOrderType.Ms8: return 8;
                case MSOrderType.Ms9: return 9;
                case MSOrderType.Ms10: return 10;
                case MSOrderType.Ng: return 11;
                case MSOrderType.Nl: return 12;
                case MSOrderType.Par: return 13;
                case MSOrderType.Any: return 14;
                default: return 0;
            }
        }

        static readonly string[] IsolationLevelKeys = [
            "MS2 Isolation Width",
            "MS3 Isolation Width",
            "MS4 Isolation Width",
            "MS5 Isolation Width",
            "MS6 Isolation Width",
            "MS7 Isolation Width",
            "MS8 Isolation Width",
            "MS9 Isolation Width",
            "MS10 Isolation Width"
        ];

        const string MonoisotopicMZKey = "Monoisotopic M/Z";
        const string ChargeStateKey = "Charge State";

        bool GetShortTrailerExtraFor(IRawDataPlus accessor, int scanNumber, string key, out short value)
        {
            if (trailerMap.TryGetValue(key, out int headerIdx))
            {
                object tmp = accessor.GetTrailerExtraValue(scanNumber, headerIdx);
                HeaderItem header = headers[headerIdx];
                if (tmp != null)
                {
                    try
                    {
                        switch (header.DataType)
                        {
                            case GenericDataTypes.SHORT:
                                value = (short)tmp;
                                return true;
                            case GenericDataTypes.LONG:
                                value = Convert.ToInt16(tmp);
                                return true;
                            case GenericDataTypes.ULONG:
                                value = Convert.ToInt16(tmp);
                                return true;
                            case GenericDataTypes.USHORT:
                                value = (short)(ushort)tmp;
                                return true;
                            default:
                                value = Convert.ToInt16(tmp);
                                return true;
                        }
                    }
                    catch (InvalidCastException)
                    {
                        value = Convert.ToInt16(tmp);
                        return true;
                    }
                }
            }
            value = 0;
            return false;
        }

        bool GetDoubleTrailerExtraFor(IRawDataPlus accessor, int scanNumber, string key, out double value)
        {
            if (trailerMap.TryGetValue(key, out int headerIdx))
            {
                object tmp = accessor.GetTrailerExtraValue(scanNumber, headerIdx);
                HeaderItem header = headers[headerIdx];
                if (tmp != null)
                {
                    try
                    {
                        switch (header.DataType)
                        {
                            case GenericDataTypes.FLOAT:
                                value = (float)tmp;
                                return true;
                            case GenericDataTypes.DOUBLE:
                                value = (double)tmp;
                                return true;
                            default:
                                value = Convert.ToDouble(tmp);
                                return true;
                        }
                    }
                    catch (InvalidCastException)
                    {
                        value = Convert.ToDouble(tmp);
                        return true;
                    }
                }
            }
            value = 0;
            return false;
        }

        /// <summary>
        /// Writes the scans at <paramref name="count"/> indices from <paramref name="first"/>,
        /// <paramref name="stride"/> apart: a count, then one record per scan. A scan that
        /// cannot be read gives a record marked as failed, with the reason.
        /// </summary>
        public Buffer ReadScans(int first, int count, int stride, ReadFlags flags)
        {
            var accessor = Accessor();
            var buffer = new Buffer();
            buffer.Int(count);
            for (var k = 0; k < count; k++)
            {
                int index = first + k * stride;
                int mark = buffer.Length;
                try
                {
                    if (index < 0 || index >= Count)
                    {
                        throw new ArgumentOutOfRangeException(nameof(first), $"scan index {index} is outside 0..{Count}");
                    }
                    WriteScan(accessor, index + 1, flags, buffer);
                }
                catch (Exception e)
                {
                    buffer.Truncate(mark);
                    buffer.Byte(0);
                    buffer.Int(index);
                    buffer.Text(e.Message);
                }
            }
            return buffer;
        }

        void WriteScan(IRawDataPlus accessor, int scanNumber, ReadFlags flags, Buffer buffer)
        {
            var stats = accessor.GetScanStatsForScanNumber(scanNumber);
            var filter = accessor.GetFilterForScanNumber(scanNumber);
            short level = MSLevelFromFilter(filter);

            buffer.Byte(1);
            buffer.Int(stats.ScanNumber - 1);
            buffer.Byte((byte)level);
            buffer.Double(stats.StartTime);
            buffer.Double(stats.LowMass);
            buffer.Double(stats.HighMass);
            buffer.Byte(AnalyzerCode(filter.MassAnalyzer));
            if (filter.CompensationVoltage == TriState.On && filter.CompensationVoltageCount > 0)
            {
                buffer.Byte(1);
                buffer.Float((float)filter.CompensationVoltageValue(0));
            }
            else
            {
                buffer.Byte(0);
            }

            WritePrecursor(accessor, scanNumber, level, filter, buffer);
            WriteFilter(filter, flags, buffer);
            WriteTrailers(accessor, scanNumber, level, flags, buffer);
            WritePeaks(accessor, scanNumber, level, stats, flags, buffer);
            WriteNoise(accessor, scanNumber, level, flags, buffer);
        }

        /// <summary>
        /// The precursor of an MSn scan: the monoisotopic m/z (else the isolated one) and charge;
        /// the isolated m/z of the scan filter's reaction; the full isolation width from the
        /// trailers, else from that reaction, and the reaction's offset of the window's centre
        /// from the isolated m/z. The Rust side works out the window.
        /// </summary>
        void WritePrecursor(IRawDataPlus accessor, int scanNumber, short msLevel, IScanFilter filter, Buffer buffer)
        {
            if (msLevel <= 1)
            {
                buffer.Byte(0);
                return;
            }
            double monoisotopicMZ = 0.0;
            short precursorCharge = 0;
            double isolationWidth = 0.0;
            GetDoubleTrailerExtraFor(accessor, scanNumber, MonoisotopicMZKey, out monoisotopicMZ);
            GetShortTrailerExtraFor(accessor, scanNumber, ChargeStateKey, out precursorCharge);
            GetDoubleTrailerExtraFor(accessor, scanNumber, IsolationLevelKeys[msLevel - 2], out isolationWidth);
            if (isolationWidth == 0.0)
            {
                isolationWidth = filter.GetIsolationWidth(msLevel - 2);
            }
            double isolationOffset = filter.GetIsolationWidthOffset(msLevel - 2);
            double isolatedMZ = filter.GetMass(msLevel - 2);
            if (monoisotopicMZ == 0.0)
            {
                monoisotopicMZ = isolatedMZ;
            }
            double energy = filter.GetEnergy(msLevel - 2);
            DissociationMap.TryGetValue(filter.GetActivation(msLevel - 2), out byte dissociation);

            buffer.Byte(1);
            buffer.Double(monoisotopicMZ);
            buffer.Int(precursorCharge);
            buffer.Double(isolatedMZ);
            buffer.Double(isolationWidth);
            buffer.Double(isolationOffset);
            buffer.Byte(dissociation);
            buffer.Double(energy);
        }

        /// <summary>
        /// The scan filter fields andes reads, as the documented members give them: the scan
        /// power, the mass precision, and per reaction its precursor mass as stored, its
        /// activation and the index of its unique mass. The Rust side interprets them.
        /// </summary>
        static void WriteFilter(IScanFilter filter, ReadFlags flags, Buffer buffer)
        {
            buffer.Byte(OrderCode(filter.MSOrder));
            buffer.Int(filter.MassPrecision);
            int n = filter.MassCount;
            buffer.Int(n);
            for (var i = 0; i < n; i++)
            {
                buffer.Double(filter.GetMass(i));
                buffer.Byte(ActivationCode(filter.GetActivation(i)));
                buffer.Int(filter.IndexToMultipleActivationIndex(i));
            }
            if ((flags & ReadFlags.FilterText) != 0)
            {
                buffer.Byte(1);
                buffer.Text(filter.ToString());
            }
            else
            {
                buffer.Byte(0);
            }
        }

        /// <summary>
        /// The trailer entries whose label may be <c>Master Scan Number</c> or, for MS3 and higher
        /// scans, the masses of the synchronous precursor selection (<c>SPS Masses</c>,
        /// <c>SPS Mass 1</c>, ...), in file order, each label without its last character (the
        /// colon); -1 when trailers are not read for the scan.
        /// </summary>
        static void WriteTrailers(IRawDataPlus accessor, int scanNumber, short level, ReadFlags flags, Buffer buffer)
        {
            if (level < 2 || (flags & ReadFlags.Trailers) == 0)
            {
                buffer.Int(-1);
                return;
            }
            var trailers = accessor.GetTrailerExtraInformation(scanNumber);
            var kept = new List<(string, string)>();
            for (var i = 0; i < trailers.Length; i++)
            {
                var label = trailers.Labels[i] ?? "";
                var trimmed = label.Length > 0 ? label.Substring(0, label.Length - 1) : label;
                if (trimmed.Contains("Master Scan Number", StringComparison.OrdinalIgnoreCase)
                    || (level > 2 && trimmed.StartsWith("SPS Mass", StringComparison.Ordinal)))
                {
                    kept.Add((trimmed, trailers.Values[i] ?? ""));
                }
            }
            buffer.Int(kept.Count);
            foreach (var (label, value) in kept)
            {
                buffer.Text(label);
                buffer.Text(value);
            }
        }

        /// <summary>
        /// The m/z and intensity arrays: the centroids of a profile scan when centroids are asked
        /// for (its centroid stream, or when it has none, as ion-trap scans, the centroids
        /// Thermo's library computes from the profile), else the scan's stored points; -1 when
        /// peaks are not read.
        /// </summary>
        static void WritePeaks(IRawDataPlus accessor, int scanNumber, short level, ScanStatistics stats, ReadFlags flags, Buffer buffer)
        {
            bool wanted = level == 1 ? (flags & ReadFlags.PeaksMs1) != 0 : (flags & ReadFlags.PeaksMsn) != 0;
            if (!wanted)
            {
                buffer.Int(-1);
                return;
            }
            if ((flags & ReadFlags.Centroid) != 0 && !stats.IsCentroidScan)
            {
                var stream = accessor.GetCentroidStream(scanNumber, true);
                if (stream == null || stream.Length == 0)
                {
                    WriteSegmented(Scan.ToCentroid(Scan.FromFile(accessor, scanNumber)).SegmentedScan, buffer);
                    return;
                }
                var masses = new List<double>();
                var intensities = new List<double>();
                foreach (var peak in stream.GetCentroids())
                {
                    masses.Add(peak.Mass);
                    intensities.Add(peak.Intensity);
                }
                buffer.Int(masses.Count);
                foreach (var m in masses)
                {
                    buffer.Double(m);
                }
                buffer.Int(intensities.Count);
                foreach (var v in intensities)
                {
                    buffer.Float((float)v);
                }
                return;
            }
            WriteSegmented(accessor.GetSegmentedScanFromScanNumber(scanNumber, null), buffer);
        }

        /// <summary>The m/z and intensity arrays of a segmented scan's points, empty when it holds none.</summary>
        static void WriteSegmented(SegmentedScan segmented, Buffer buffer)
        {
            int nm = Math.Min(segmented.PositionCount, segmented.Positions?.Length ?? 0);
            int ni = Math.Min(segmented.PositionCount, segmented.Intensities?.Length ?? 0);
            buffer.Int(nm);
            for (var i = 0; i < nm; i++)
            {
                buffer.Double(segmented.Positions[i]);
            }
            buffer.Int(ni);
            for (var i = 0; i < ni; i++)
            {
                buffer.Float((float)segmented.Intensities[i]);
            }
        }

        /// <summary>
        /// The centroid masses and noise of the scan's advanced packet data: -2 when noise is
        /// not read for the scan, -1 for an array the file does not hold.
        /// </summary>
        static void WriteNoise(IRawDataPlus accessor, int scanNumber, short level, ReadFlags flags, Buffer buffer)
        {
            if (level < 2 || (flags & ReadFlags.Noise) == 0)
            {
                buffer.Int(-2);
                return;
            }
            var peaks = accessor.GetAdvancedPacketData(scanNumber)?.CentroidData;
            var masses = peaks?.Masses;
            var noises = peaks?.Noises;
            if (masses == null)
            {
                buffer.Int(-1);
            }
            else
            {
                buffer.Int(masses.Length);
                foreach (var m in masses)
                {
                    buffer.Double(m);
                }
            }
            if (noises == null)
            {
                buffer.Int(-1);
            }
            else
            {
                buffer.Int(noises.Length);
                foreach (var v in noises)
                {
                    buffer.Float((float)v);
                }
            }
        }
    }

    /// <summary>
    /// The functions Rust calls. Every one catches its exceptions: an exception that left an
    /// unmanaged entry point would end the process.
    /// </summary>
    public static unsafe class Exports
    {
        static readonly ConcurrentDictionary<long, Reader> Readers = new ConcurrentDictionary<long, Reader>();
        static long counter;

        static Reader Find(long handle) => Readers.TryGetValue(handle, out var reader) ? reader : null;

        static long Native(byte[] bytes, byte** output)
        {
            byte* p = (byte*)NativeMemory.Alloc((nuint)Math.Max(bytes.Length, 1));
            Marshal.Copy(bytes, 0, (IntPtr)p, bytes.Length);
            *output = p;
            return bytes.Length;
        }

        /// <summary>Opens a .raw file; the handle is registered even when opening failed, so its status and message can be read.</summary>
        [UnmanagedCallersOnly]
        public static long Open(byte* path, int length)
        {
            try
            {
                var text = Encoding.UTF8.GetString(path, length);
                var reader = new Reader(text);
                long handle = Interlocked.Increment(ref counter);
                Readers[handle] = reader;
                return handle;
            }
            catch
            {
                return 0;
            }
        }

        /// <summary>0 when open, 1 for a missing file, 2 for a file that is not a .raw, 999 for any other failure.</summary>
        [UnmanagedCallersOnly]
        public static int Status(long handle)
        {
            return Find(handle)?.Status ?? Reader.Error;
        }

        [UnmanagedCallersOnly]
        public static long Message(long handle, byte** output)
        {
            try
            {
                return Native(Encoding.UTF8.GetBytes(Find(handle)?.Message ?? "unknown handle"), output);
            }
            catch
            {
                *output = null;
                return -1;
            }
        }

        [UnmanagedCallersOnly]
        public static int Count(long handle)
        {
            return Find(handle)?.Count ?? 0;
        }

        /// <summary>
        /// The scan records of <see cref="Reader.ReadScans"/> in native memory, their byte count in
        /// <paramref name="length"/>; 0, or -1 with the UTF-8 error text and its byte count there instead.
        /// </summary>
        [UnmanagedCallersOnly]
        public static int ReadScans(long handle, int first, int count, int stride, int flags, byte** output, long* length)
        {
            *output = null;
            *length = 0;
            try
            {
                var reader = Find(handle) ?? throw new InvalidOperationException("unknown handle");
                var buffer = reader.ReadScans(first, count, stride, (ReadFlags)flags);
                *output = buffer.ToNative();
                *length = buffer.Length;
                return 0;
            }
            catch (Exception e)
            {
                try
                {
                    *length = Native(Encoding.UTF8.GetBytes(e.Message ?? e.GetType().Name), output);
                }
                catch
                {
                    *output = null;
                    *length = 0;
                }
                return -1;
            }
        }

        [UnmanagedCallersOnly]
        public static void Free(byte* data)
        {
            if (data != null)
            {
                NativeMemory.Free(data);
            }
        }

        [UnmanagedCallersOnly]
        public static void Close(long handle)
        {
            try
            {
                if (Readers.TryRemove(handle, out var reader))
                {
                    reader.Dispose();
                }
            }
            catch
            {
            }
        }
    }
}
