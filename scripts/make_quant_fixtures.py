#!/usr/bin/env python3
"""Generate the synthetic quantification fixtures in test-fixtures/.

Two small mzML files built from six BSA tryptic peptides with pyOpenMS
(`pip install pyopenms`):

* lfq_synthetic.mzML.gz   — label-free: MS1 scans at 1 Hz over 240 s with each
  peptide eluting as a Gaussian (sigma 4 s) of known apex intensity, plus one
  HCD MS2 per peptide 2 s before its apex. Used by the `--lfq` end-to-end test,
  which checks the integrated areas against the designed intensities.
* tmt10_synthetic.mzML.gz — TMT10: the same peptides carrying TMT on K and the
  N-terminus; every MS2 holds the ten reporter ions in the designed channel
  pattern (channels 6..10 at twice channels 1..5), an SPS-MS3 scan referencing
  the MS2 carries a different pattern (1..10 × scale), and the MS1 of the
  second peptide carries an interfering peak inside its isolation window so its
  precursor purity is 2/3.

With `--mbr` it writes three label-free runs for the match-between-runs
end-to-end test instead (no pyOpenMS-specific options beyond the above):

* mbr_run{1,2,3}.mzML.gz — every BSA tryptic peptide of 7-25 residues with at
  most one missed cleavage and no methionine (cysteines carbamidomethylated),
  at charge 2, and the ones of 12 or more residues also at charge 3. Each
  precursor elutes as a Gaussian (sigma 4 s, in run time) at its consensus RT
  mapped through the run's warp: `t`, `1.05 t + 20` and `t + 15 sin(t / 600)`.
  The six peptides of the design above keep their roles: peptide 4
  (HLVDEPQNLIK) is never triggered for MS2 in run 3, and peptide 6
  (DAFLGSFLYEYSR) is absent from MS1 in every run and has an MS2 only in run 1.
  Every other precursor is triggered with probability 0.7 per run, so each run
  has untriggered precursors to transfer. The alignment needs 50 anchors per
  run and the transfer FDR needs 100 training rows per fold, which six
  peptides cannot give.

With `--silac` it writes two SILAC duplex runs for the `--label` end-to-end
test instead:

* silac_run{1,2}.mzML.gz — the MBR precursors, each as a light and a heavy
  (Lys8/Arg10) channel at the H/L ratio `SILAC_RATIOS[k % 4]` (both runs), so
  the channels share one elution profile; every tenth peptide has no heavy
  channel at all. Each channel is triggered for MS2 independently with
  probability `SILAC_TRIGGER_PROBABILITY`, so many groups are identified in one
  channel only (match between channels) and some in one run only (match
  between runs). Run 2 is warped by `1.05 t + 20`. Every
  `SILAC_NOISE_MS2_EVERY_S` seconds a poor MS2 is added: the precursor of a
  random channel species triggered in that run, with `SILAC_NOISE_TRUE_IONS` of its fragment ions
  among `SILAC_NOISE_PEAKS` random peaks, so that some targets score like
  decoys, as in real data.

With `--dimethyl` it writes one dimethyl triplex run instead:

* dimethyl_run1.mzML.gz — the MBR precursors with every amine (K and the
  N-terminus) dimethylated, as light (+28.0313), medium (2H(4), +32.0564) and
  heavy (2H(6)13C(2), +36.0757) channels at L:M:H = `DIMETHYL_RATIOS[k % 3]`
  (of their monoisotopes). The deuterated channels elute
  `DIMETHYL_RT_SHIFT_S` earlier and carry their lower isotopologues at 2H
  enrichment `DIMETHYL_2H_ENRICHMENT` (molecules one or two 2H short, at
  `-1.00628 Da` each). The medium's monoisotope shares a centroid with the
  light M+4 at charge 2 (about 5 ppm apart).

With `--xl-label` it writes one run of BSA cross-linked with a light/heavy reagent pair for
the labelled cross-link quantification end-to-end test instead:

* xl_label_run1.mzML.gz — `XL_LABEL_LINKS` K-K cross-links between BSA peptides with one
  missed cleavage at the linked lysine, each formed with BS3 (C8H10O2, +138.0681) and with
  BS3-d4 (C8H6 2H4 O2, +142.0932) at H:L `XL_LABEL_RATIO` (of all isotopologues of each
  channel), at the charges of `XL_LABEL_CHARGES` whose monoisotopic m/z is at most
  `XL_LABEL_MAX_MZ`. The heavy channel elutes `XL_LABEL_RT_SHIFT_S`
  earlier and carries its lower isotopologues at 2H enrichment `XL_LABEL_2H_ENRICHMENT`.
  Each channel of each charge is triggered for MS2 independently with probability
  `XL_LABEL_TRIGGER_PROBABILITY`; an MS2 holds the b and y ions of both peptides, those that
  contain the linked lysine carrying the partner peptide and the linker, at charges 1 up to
  one below the precursor's.

The exact numbers the tests assert are the constants below.

Usage: scripts/make_quant_fixtures.py [--out test-fixtures] [--mbr | --silac | --dimethyl | --xl-label]
"""
import argparse
import gzip
import math
import os
import random
import shutil

import pyopenms as p

PEPTIDES = [
    # sequence, apex RT (s), apex intensity (mono), charge
    ("LVNELTEFAK", 40.0, 1.0e6, 2),
    ("YLYEIAR", 70.0, 5.0e5, 2),
    ("AEFVEVTK", 100.0, 2.0e6, 2),
    ("HLVDEPQNLIK", 130.0, 8.0e5, 2),
    ("LGEYGFQNALIVR", 160.0, 3.0e5, 2),
    ("DAFLGSFLYEYSR", 190.0, 1.5e6, 2),
]
SIGMA_S = 4.0
GRADIENT_S = 240
MS2_BEFORE_APEX_S = 2.0
N_ISOTOPES = 5
TMT_REPORTERS = [126.127726, 127.124761, 127.131081, 128.128116, 128.134436,
                 129.131471, 129.137790, 130.134825, 130.141145, 131.138180]
# MS2 reporter pattern: channels 1..5 at 1x, 6..10 at 2x (times the peptide scale)
TMT_MS2_PATTERN = [1, 1, 1, 1, 1, 2, 2, 2, 2, 2]
# MS3 reporter pattern: 1..10 (times the peptide scale / 2)
TMT_MS3_PATTERN = list(range(1, 11))
TMT_SCALE = 2.0e4
# The second peptide gets an interfering MS1 peak at 0.3 Th above its mono
# with half the mono intensity: purity = envelope / (envelope + interferer).
INTERFERED_PEPTIDE = 1
INTERFERER_OFFSET = 0.3
INTERFERER_FRACTION = 0.5


def envelope(seq: p.AASequence, n: int):
    gen = p.CoarseIsotopePatternGenerator(n)
    dist = seq.getFormula().getIsotopeDistribution(gen)
    return [c.getIntensity() for c in dist.getContainer()]


def fragments(seq: p.AASequence, charge: int):
    """Theoretical b/y ions (charge 1 and 2) with a deterministic intensity shape."""
    tsg = p.TheoreticalSpectrumGenerator()
    params = tsg.getParameters()
    params.setValue("add_b_ions", "true")
    params.setValue("add_y_ions", "true")
    params.setValue("add_metainfo", "true")
    tsg.setParameters(params)
    spec = p.MSSpectrum()
    tsg.getSpectrum(spec, seq, 1, min(2, charge))
    names = spec.getStringDataArrays()[0]
    out = []
    n = seq.size()
    for i in range(spec.size()):
        name = names[i].decode() if isinstance(names[i], bytes) else str(names[i])
        mz = spec[i].getMZ()
        # y ions strong and rising with length, b ions weaker.
        try:
            idx = int(name[1:].split("+")[0].split("-")[0])
        except ValueError:
            idx = 1
        if name.startswith("y"):
            inten = 2000.0 * (0.4 + idx / n)
        else:
            inten = 600.0 * (0.4 + idx / n)
        if "++" in name:
            inten *= 0.3
        out.append((mz, inten))
    return out


def make_run(tmt: bool, path: str):
    rnd = random.Random(7 if tmt else 11)
    exp = p.MSExperiment()
    instrument = exp.getInstrument()
    analyzer = p.MassAnalyzer()
    analyzer.setType(p.MassAnalyzer.AnalyzerType.ORBITRAP)
    instrument.setMassAnalyzers([analyzer])
    instrument.setName("Q Exactive")
    exp.setInstrument(instrument)

    peps = []
    for seq_str, apex_rt, apex_int, z in PEPTIDES:
        if tmt:
            s = ".(TMT6plex)" + seq_str.replace("K", "K(TMT6plex)")
        else:
            s = seq_str
        seq = p.AASequence.fromString(s)
        mono = seq.getMonoWeight(p.Residue.ResidueType.Full, z) / z
        peps.append((seq, mono, apex_rt, apex_int, z, envelope(seq, N_ISOTOPES)))

    scan = 1
    spectra = []
    ms2_of = {}
    t = 0.0
    while t <= GRADIENT_S:
        ms1 = p.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(t)
        ms1.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
        ms1.setType(p.SpectrumSettings.SpectrumType.CENTROID)
        peaks = []
        # background: 200 random low-intensity peaks
        for _ in range(200):
            peaks.append((rnd.uniform(350.0, 1500.0), rnd.uniform(50.0, 400.0)))
        for k, (seq, mono, apex_rt, apex_int, z, env) in enumerate(peps):
            g = math.exp(-0.5 * ((t - apex_rt) / SIGMA_S) ** 2)
            if g < 1e-3:
                continue
            for i, e in enumerate(env):
                inten = apex_int * e / env[0] * g
                if inten > 10.0:
                    peaks.append((mono + i * 1.0033548 / z, inten))
            if k == INTERFERED_PEPTIDE:
                peaks.append((mono + INTERFERER_OFFSET, apex_int * INTERFERER_FRACTION * g))
        peaks.sort()
        ms1.set_peaks(([mz for mz, _ in peaks], [it for _, it in peaks]))
        spectra.append(ms1)
        scan += 1
        # MS2 (and MS3) for peptides whose trigger time falls in this cycle
        for k, (seq, mono, apex_rt, apex_int, z, env) in enumerate(peps):
            trigger = apex_rt - MS2_BEFORE_APEX_S
            if not (t <= trigger < t + 1.0):
                continue
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.4)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            pre = p.Precursor()
            pre.setMZ(mono)
            pre.setCharge(z)
            pre.setIntensity(apex_int)
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({p.Precursor.ActivationMethod.HCD})
            ms2.setPrecursors([pre])
            frag = fragments(seq, z)
            if tmt:
                scale = TMT_SCALE * (k + 1)
                frag += [(mz, scale * f) for mz, f in zip(TMT_REPORTERS, TMT_MS2_PATTERN)]
            frag.sort()
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            ms2_of[k] = ms2.getNativeID()
            scan += 1
            if tmt:
                ms3 = p.MSSpectrum()
                ms3.setMSLevel(3)
                ms3.setRT(t + 0.6)
                ms3.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
                ms3.setType(p.SpectrumSettings.SpectrumType.CENTROID)
                notch = p.Precursor()
                notch.setMZ(frag[-3][0])
                notch.setCharge(1)
                notch.setMetaValue("spectrum_ref", ms2.getNativeID())
                notch.setActivationMethods({p.Precursor.ActivationMethod.HCD})
                ms3.setPrecursors([notch])
                scale = TMT_SCALE * (k + 1) / 2.0
                rep = [(mz, scale * f) for mz, f in zip(TMT_REPORTERS, TMT_MS3_PATTERN)]
                ms3.set_peaks(([mz for mz, _ in rep], [it for _, it in rep]))
                spectra.append(ms3)
                scan += 1
        t += 1.0

    exp.setSpectra(spectra)
    tmp = path[:-3] if path.endswith(".gz") else path
    p.MzMLFile().store(tmp, exp)
    if path.endswith(".gz"):
        with open(tmp, "rb") as src, gzip.open(path, "wb", compresslevel=9) as dst:
            shutil.copyfileobj(src, dst)
        os.remove(tmp)
    print(f"wrote {path}: {len(spectra)} spectra, MS2 scans {ms2_of}")


MBR_SIGMA_S = 4.0
MBR_FIRST_APEX_S = 60.0
MBR_LAST_APEX_S = 660.0
MBR_TAIL_S = 60.0
MBR_BACKGROUND_PEAKS = 10
MBR_TRIGGER_PROBABILITY = 0.7
MBR_CHARGE3_MIN_LENGTH = 12
MBR_CHARGE3_FRACTION = 0.4
# Design roles (0-based into PEPTIDES): never triggered in run 3 (index 2),
# and absent from MS1 everywhere with an MS2 in run 1 only.
MBR_UNTRIGGERED = (3, 2)
MBR_MS1_ABSENT = 5
MBR_WARPS = [
    lambda t: t,
    lambda t: 1.05 * t + 20.0,
    lambda t: t + 15.0 * math.sin(t / 600.0),
]


def hcd_activation():
    """The HCD activation enum value (its location differs between pyOpenMS releases)."""
    enum = getattr(p.Precursor, "ActivationMethod", None) or p.ActivationMethod
    return enum.HCD


def bsa_peptides(fasta: str):
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">"))
    pieces, cur = [], ""
    for i, aa in enumerate(seq):
        cur += aa
        nxt = seq[i + 1] if i + 1 < len(seq) else ""
        if aa in "KR" and nxt != "P":
            pieces.append(cur)
            cur = ""
    if cur:
        pieces.append(cur)
    out = set()
    for i in range(len(pieces)):
        for mc in (0, 1):
            if i + mc < len(pieces):
                pep = "".join(pieces[i : i + mc + 1])
                if 7 <= len(pep) <= 25 and "M" not in pep:
                    out.add(pep)
    return sorted(out)


def mbr_precursors(fasta: str):
    """(sequence, charge, consensus apex RT, apex intensity of the mono)."""
    rnd = random.Random(23)
    design = [s for s, *_ in PEPTIDES]
    fillers = [s for s in bsa_peptides(fasta) if s not in design]
    rnd.shuffle(fillers)
    peptides = design + fillers
    n = len(peptides)
    slots = [MBR_FIRST_APEX_S + k * (MBR_LAST_APEX_S - MBR_FIRST_APEX_S) / (n - 1) for k in range(n)]
    rnd.shuffle(slots)
    out = []
    for k, seq in enumerate(peptides):
        if k < len(PEPTIDES):
            apex_int = PEPTIDES[k][2]
        else:
            apex_int = 10 ** rnd.uniform(5.3, 6.7)
        out.append((seq, 2, slots[k], apex_int))
        if len(seq) >= MBR_CHARGE3_MIN_LENGTH:
            out.append((seq, 3, slots[k], apex_int * MBR_CHARGE3_FRACTION))
    return out


def make_mbr_run(run: int, precursors, path: str):
    rnd = random.Random(101 + run)
    warp = MBR_WARPS[run]
    exp = p.MSExperiment()
    instrument = exp.getInstrument()
    analyzer = p.MassAnalyzer()
    analyzer.setType(p.MassAnalyzer.AnalyzerType.ORBITRAP)
    instrument.setMassAnalyzers([analyzer])
    instrument.setName("Q Exactive")
    exp.setInstrument(instrument)

    peps = []
    design = [s for s, *_ in PEPTIDES]
    for seq_str, z, apex_c, apex_int in precursors:
        s = seq_str.replace("C", "C(Carbamidomethyl)")
        seq = p.AASequence.fromString(s)
        mono = seq.getMonoWeight(p.Residue.ResidueType.Full, z) / z
        k = design.index(seq_str) if seq_str in design else None
        in_ms1 = k != MBR_MS1_ABSENT
        if k == MBR_MS1_ABSENT:
            triggered = run == 0
        elif (k, run) == MBR_UNTRIGGERED:
            triggered = False
        elif k is not None:
            triggered = True
        else:
            triggered = rnd.random() < MBR_TRIGGER_PROBABILITY
        peps.append((seq, mono, warp(apex_c), apex_int, z, envelope(seq, N_ISOTOPES), in_ms1, triggered))

    end = max(warp(MBR_LAST_APEX_S), MBR_LAST_APEX_S) + MBR_TAIL_S
    scan = 1
    spectra = []
    t = 0.0
    while t <= end:
        ms1 = p.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(t)
        ms1.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
        ms1.setType(p.SpectrumSettings.SpectrumType.CENTROID)
        peaks = [(rnd.uniform(350.0, 1500.0), rnd.uniform(50.0, 400.0)) for _ in range(MBR_BACKGROUND_PEAKS)]
        for seq, mono, apex_rt, apex_int, z, env, in_ms1, _ in peps:
            if not in_ms1:
                continue
            g = math.exp(-0.5 * ((t - apex_rt) / MBR_SIGMA_S) ** 2)
            if g < 1e-3:
                continue
            for i, e in enumerate(env):
                inten = apex_int * e / env[0] * g
                if inten > 10.0:
                    peaks.append((mono + i * 1.0033548 / z, inten))
        peaks.sort()
        ms1.set_peaks(([mz for mz, _ in peaks], [it for _, it in peaks]))
        spectra.append(ms1)
        scan += 1
        j = 0
        for seq, mono, apex_rt, apex_int, z, env, in_ms1, triggered in peps:
            trigger = apex_rt - MS2_BEFORE_APEX_S
            if not triggered or not (t <= trigger < t + 1.0):
                continue
            j += 1
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.05 * j)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            pre = p.Precursor()
            pre.setMZ(mono)
            pre.setCharge(z)
            pre.setIntensity(apex_int)
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({hcd_activation()})
            ms2.setPrecursors([pre])
            frag = sorted(fragments(seq, z))
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            scan += 1
        t += 1.0

    exp.setSpectra(spectra)
    tmp = path[:-3]
    opts = p.PeakFileOptions()
    opts.setIntensity32Bit(True)
    opts.setCompression(True)
    f = p.MzMLFile()
    f.setOptions(opts)
    f.store(tmp, exp)
    with open(tmp, "rb") as src, gzip.open(path, "wb", compresslevel=9) as dst:
        shutil.copyfileobj(src, dst)
    os.remove(tmp)
    n_ms2 = sum(1 for x in peps if x[7])
    print(f"wrote {path}: {len(spectra)} spectra, {len(peps)} precursors, {n_ms2} triggered")


# The labelled-pair fixtures emit the envelope up to M+7, so that a channel's
# measured pattern is its whole pattern.
LABEL_ISOTOPES = 8
SILAC_RATIOS = [1.0, 0.5, 2.0, 0.25]
SILAC_HEAVY_ABSENT_EVERY = 10
SILAC_TRIGGER_PROBABILITY = 0.6
SILAC_WARPS = [lambda t: t, lambda t: 1.05 * t + 20.0]
SILAC_NOISE_MS2_EVERY_S = 4
SILAC_NOISE_PEAKS = 40
SILAC_NOISE_TRUE_IONS = 4


def silac_heavy(seq_str: str) -> str:
    out = ""
    for aa in seq_str:
        if aa == "K":
            out += "K(Label:13C(6)15N(2))"
        elif aa == "R":
            out += "R(Label:13C(6)15N(4))"
        elif aa == "C":
            out += "C(Carbamidomethyl)"
        else:
            out += aa
    return out


def make_silac_run(run: int, precursors, path: str):
    rnd = random.Random(301 + run)
    noise = random.Random(401 + run)
    warp = SILAC_WARPS[run]
    exp = p.MSExperiment()
    instrument = exp.getInstrument()
    analyzer = p.MassAnalyzer()
    analyzer.setType(p.MassAnalyzer.AnalyzerType.ORBITRAP)
    instrument.setMassAnalyzers([analyzer])
    instrument.setName("Q Exactive")
    exp.setInstrument(instrument)

    species = []
    seen = {}
    for seq_str, z, apex_c, apex_int in precursors:
        if not any(aa in "KR" for aa in seq_str):
            continue
        k = seen.setdefault(seq_str, len(seen))
        ratio = 0.0 if k % SILAC_HEAVY_ABSENT_EVERY == SILAC_HEAVY_ABSENT_EVERY - 1 else SILAC_RATIOS[k % 4]
        for heavy, scale in ((False, 1.0), (True, ratio)):
            if scale <= 0.0:
                continue
            s = silac_heavy(seq_str) if heavy else seq_str.replace("C", "C(Carbamidomethyl)")
            seq = p.AASequence.fromString(s)
            mono = seq.getMonoWeight(p.Residue.ResidueType.Full, z) / z
            triggered = rnd.random() < SILAC_TRIGGER_PROBABILITY
            species.append((seq, mono, warp(apex_c), apex_int * scale, z, envelope(seq, LABEL_ISOTOPES), triggered))

    identified = [x for x in species if x[6]]
    end = max(warp(MBR_LAST_APEX_S), MBR_LAST_APEX_S) + MBR_TAIL_S
    scan = 1
    spectra = []
    t = 0.0
    while t <= end:
        ms1 = p.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(t)
        ms1.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
        ms1.setType(p.SpectrumSettings.SpectrumType.CENTROID)
        peaks = [(rnd.uniform(350.0, 1500.0), rnd.uniform(50.0, 400.0)) for _ in range(MBR_BACKGROUND_PEAKS)]
        for seq, mono, apex_rt, apex_int, z, env, _ in species:
            g = math.exp(-0.5 * ((t - apex_rt) / MBR_SIGMA_S) ** 2)
            if g < 1e-3:
                continue
            for i, e in enumerate(env):
                inten = apex_int * e / env[0] * g
                if inten > 10.0:
                    peaks.append((mono + i * 1.0033548 / z, inten))
        peaks.sort()
        ms1.set_peaks(([mz for mz, _ in peaks], [it for _, it in peaks]))
        spectra.append(ms1)
        scan += 1
        j = 0
        for seq, mono, apex_rt, apex_int, z, env, triggered in species:
            trigger = apex_rt - MS2_BEFORE_APEX_S
            if not triggered or not (t <= trigger < t + 1.0):
                continue
            j += 1
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.05 * j)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            pre = p.Precursor()
            pre.setMZ(mono)
            pre.setCharge(z)
            pre.setIntensity(apex_int)
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({hcd_activation()})
            ms2.setPrecursors([pre])
            frag = sorted(fragments(seq, z))
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            scan += 1
        if int(t) % SILAC_NOISE_MS2_EVERY_S == 0:
            j += 1
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.05 * j)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            seq, mono, _, _, z, _, _ = noise.choice(identified)
            pre = p.Precursor()
            pre.setMZ(mono)
            pre.setCharge(z)
            pre.setIntensity(1.0e5)
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({hcd_activation()})
            ms2.setPrecursors([pre])
            true_ions = noise.sample(fragments(seq, z), SILAC_NOISE_TRUE_IONS)
            frag = sorted(
                [(mz, noise.uniform(100.0, 1500.0)) for mz, _ in true_ions]
                + [(noise.uniform(150.0, 1600.0), noise.uniform(100.0, 1500.0)) for _ in range(SILAC_NOISE_PEAKS)]
            )
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            scan += 1
        t += 1.0

    exp.setSpectra(spectra)
    tmp = path[:-3]
    opts = p.PeakFileOptions()
    opts.setIntensity32Bit(True)
    opts.setCompression(True)
    f = p.MzMLFile()
    f.setOptions(opts)
    f.store(tmp, exp)
    with open(tmp, "rb") as src, gzip.open(path, "wb", compresslevel=9) as dst:
        shutil.copyfileobj(src, dst)
    os.remove(tmp)
    n_ms2 = sum(1 for x in species if x[6])
    print(f"wrote {path}: {len(spectra)} spectra, {len(species)} channel species, {n_ms2} triggered")


DIMETHYL_RATIOS = [(1.0, 1.0, 1.0), (1.0, 0.5, 0.25), (0.25, 1.0, 2.0)]
DIMETHYL_MODS = ["Dimethyl", "Dimethyl:2H(4)", "Dimethyl:2H(6)13C(2)"]
DIMETHYL_DEUTERIUM = [0, 4, 6]
DIMETHYL_RT_SHIFT_S = [0.0, -1.5, -3.0]
DIMETHYL_2H_ENRICHMENT = 0.99
D_H = 2.014101778 - 1.007825032


def dimethyl_sequence(seq_str: str, mod: str) -> str:
    out = f".({mod})"
    for aa in seq_str:
        if aa == "K":
            out += f"K({mod})"
        elif aa == "C":
            out += "C(Carbamidomethyl)"
        else:
            out += aa
    return out


def make_dimethyl_run(precursors, path: str):
    rnd = random.Random(401)
    exp = p.MSExperiment()
    instrument = exp.getInstrument()
    analyzer = p.MassAnalyzer()
    analyzer.setType(p.MassAnalyzer.AnalyzerType.ORBITRAP)
    instrument.setMassAnalyzers([analyzer])
    instrument.setName("Q Exactive")
    exp.setInstrument(instrument)

    species = []
    seen = {}
    for seq_str, z, apex_c, apex_int in precursors:
        k = seen.setdefault(seq_str, len(seen))
        ratios = DIMETHYL_RATIOS[k % len(DIMETHYL_RATIOS)]
        n_amines = 1 + seq_str.count("K")
        for c, mod in enumerate(DIMETHYL_MODS):
            seq = p.AASequence.fromString(dimethyl_sequence(seq_str, mod))
            mono = seq.getMonoWeight(p.Residue.ResidueType.Full, z) / z
            env = envelope(seq, LABEL_ISOTOPES)
            # Lower isotopologues: j of the n 2H atoms are 1H.
            n = DIMETHYL_DEUTERIUM[c] * n_amines
            q = 1.0 - DIMETHYL_2H_ENRICHMENT
            lower = [math.comb(n, j) * q**j * (1 - q) ** (n - j) for j in range(3)] if n else [1.0, 0.0, 0.0]
            triggered = rnd.random() < SILAC_TRIGGER_PROBABILITY
            species.append((seq, mono, apex_c + DIMETHYL_RT_SHIFT_S[c], apex_int * ratios[c], z, env, lower, triggered))

    end = MBR_LAST_APEX_S + MBR_TAIL_S
    scan = 1
    spectra = []
    t = 0.0
    while t <= end:
        ms1 = p.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(t)
        ms1.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
        ms1.setType(p.SpectrumSettings.SpectrumType.CENTROID)
        peaks = [(rnd.uniform(350.0, 1500.0), rnd.uniform(50.0, 400.0)) for _ in range(MBR_BACKGROUND_PEAKS)]
        for seq, mono, apex_rt, apex_int, z, env, lower, _ in species:
            g = math.exp(-0.5 * ((t - apex_rt) / MBR_SIGMA_S) ** 2)
            if g < 1e-3:
                continue
            for j, w in enumerate(lower):
                for i, e in enumerate(env):
                    # apex_int is the fully labelled monoisotope's.
                    inten = apex_int * e / env[0] * w / lower[0] * g
                    if inten > 10.0:
                        peaks.append((mono - j * D_H / z + i * 1.0033548 / z, inten))
        # Peaks closer than the resolution are one centroid.
        peaks.sort()
        merged = []
        for mz, it in peaks:
            if merged and mz - merged[-1][0] < merged[-1][0] * 8e-6:
                pm, pi = merged[-1]
                merged[-1] = ((pm * pi + mz * it) / (pi + it), pi + it)
            else:
                merged.append((mz, it))
        ms1.set_peaks(([mz for mz, _ in merged], [it for _, it in merged]))
        spectra.append(ms1)
        scan += 1
        j = 0
        for seq, mono, apex_rt, apex_int, z, env, lower, triggered in species:
            trigger = apex_rt - MS2_BEFORE_APEX_S
            if not triggered or not (t <= trigger < t + 1.0):
                continue
            j += 1
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.05 * j)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            pre = p.Precursor()
            pre.setMZ(mono)
            pre.setCharge(z)
            pre.setIntensity(apex_int)
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({hcd_activation()})
            ms2.setPrecursors([pre])
            frag = sorted(fragments(seq, z))
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            scan += 1
        t += 1.0

    exp.setSpectra(spectra)
    tmp = path[:-3]
    opts = p.PeakFileOptions()
    opts.setIntensity32Bit(True)
    opts.setCompression(True)
    f = p.MzMLFile()
    f.setOptions(opts)
    f.store(tmp, exp)
    with open(tmp, "rb") as src, gzip.open(path, "wb", compresslevel=9) as dst:
        shutil.copyfileobj(src, dst)
    os.remove(tmp)
    n_ms2 = sum(1 for x in species if x[7])
    print(f"wrote {path}: {len(spectra)} spectra, {len(species)} channel species, {n_ms2} triggered")


XL_LABEL_LINKS = 30
XL_LABEL_LINKS_PER_PEPTIDE = 3
XL_LABEL_RATIO = 0.5
XL_LABEL_CHARGES = (3, 4, 5)
XL_LABEL_RT_SHIFT_S = -3.0
XL_LABEL_2H_ENRICHMENT = 0.99
XL_LABEL_2H_ATOMS = 4
XL_LABEL_TRIGGER_PROBABILITY = 0.7
XL_LABEL_MASS_DA = (3000.0, 5000.0)
XL_LABEL_MAX_MZ = 1600.0
# log10 of the summed intensity of all isotopologues and charges of a light channel at its apex
XL_LABEL_LOG10_TOTAL = (5.5, 6.5)
XL_LABEL_ISOTOPES = 14
XL_LABEL_FIRST_APEX_S = 60.0
XL_LABEL_LAST_APEX_S = 600.0
XL_LABEL_BACKGROUND_PEAKS = 150
XL_LABEL_BACKGROUND_LOG = (math.log(0.2), math.log(4.0))
# An MS1 centroid carries a log-normal intensity noise of XL_LABEL_INTENSITY_NOISE and is
# recorded when it reaches a threshold that is itself log-normal around
# XL_LABEL_DETECTION_THRESHOLD with log standard deviation XL_LABEL_DETECTION_NOISE, so the
# weakest centroids a scan records lie below the threshold, as on an Orbitrap; background
# peaks are 0.2-4 thresholds high. Peaks closer than XL_LABEL_RESOLUTION (relative) are one
# centroid, so the heavy monoisotope merges with the light M+4 (2-4 ppm apart).
XL_LABEL_DETECTION_THRESHOLD = 2000.0
XL_LABEL_DETECTION_NOISE = 0.5
XL_LABEL_INTENSITY_NOISE = 0.1
XL_LABEL_RESOLUTION = 8e-6
XL_LABEL_LINKER = "C8H10O2"
PROTON = 1.007276467


def linked_peptides(fasta: str):
    """BSA peptides of 7-25 residues with one missed cleavage, at their only internal K, and
    no M."""
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">"))
    pieces, cur = [], ""
    for i, aa in enumerate(seq):
        cur += aa
        nxt = seq[i + 1] if i + 1 < len(seq) else ""
        if aa in "KR" and nxt != "P":
            pieces.append(cur)
            cur = ""
    out = []
    for a, b in zip(pieces, pieces[1:]):
        pep = a + b
        if a.endswith("K") and pep[:-1].count("K") == 1 and 7 <= len(pep) <= 25 and "M" not in pep:
            out.append((pep, len(a) - 1))
    return sorted(set(out))


def xl_fragments(seqs, sites, masses, linker: float, z: int):
    """b and y ions of both peptides; an ion that contains its peptide's linked K also carries
    the partner peptide and the linker, at charges 1 up to z - 1."""
    out = []
    for k in range(2):
        seq, site, partner = seqs[k], sites[k], masses[1 - k]
        n = seq.size()
        for i in range(1, n):
            for kind, ion, linked in (
                ("b", seq.getPrefix(i), i - 1 >= site),
                ("y", seq.getSuffix(n - i), i <= site),
            ):
                t = ion.getMonoWeight(
                    p.Residue.ResidueType.BIon if kind == "b" else p.Residue.ResidueType.YIon, 0
                )
                length = ion.size()
                base = (2000.0 if kind == "y" else 600.0) * (0.4 + length / n)
                if linked:
                    for c in range(1, z):
                        out.append(((t + partner + linker + c * PROTON) / c, base * (0.6 if c > 1 else 1.0)))
                else:
                    out.append(((t + PROTON), base))
    return sorted(out)


def make_xl_label_run(fasta: str, path: str):
    rnd = random.Random(503)
    exp = p.MSExperiment()
    instrument = exp.getInstrument()
    analyzer = p.MassAnalyzer()
    analyzer.setType(p.MassAnalyzer.AnalyzerType.ORBITRAP)
    instrument.setMassAnalyzers([analyzer])
    instrument.setName("Q Exactive")
    exp.setInstrument(instrument)

    peptides = []
    for pep, site in linked_peptides(fasta):
        seq = p.AASequence.fromString(pep.replace("C", "C(Carbamidomethyl)"))
        peptides.append((seq, site))
    light = p.EmpiricalFormula(XL_LABEL_LINKER)
    linker_mass = [light.getMonoWeight(), light.getMonoWeight() + XL_LABEL_2H_ATOMS * D_H]
    rnd.shuffle(peptides)
    links, used = [], {}
    for rank in range(XL_LABEL_LINKS_PER_PEPTIDE):
        for i, (sa, ka) in enumerate(peptides):
            for sb, kb in peptides[i + 1 :]:
                mass = sa.getMonoWeight() + sb.getMonoWeight() + linker_mass[0]
                key_a, key_b = sa.toString(), sb.toString()
                if (
                    len(links) == XL_LABEL_LINKS
                    or used.get(key_a, 0) > rank
                    or used.get(key_b, 0) > rank
                    or (key_a, key_b) in {(a[0].toString(), b[0].toString()) for a, b in links}
                    or not XL_LABEL_MASS_DA[0] <= mass <= XL_LABEL_MASS_DA[1]
                ):
                    continue
                links.append(((sa, ka), (sb, kb)))
                used[key_a] = used.get(key_a, 0) + 1
                used[key_b] = used.get(key_b, 0) + 1
                break
    if len(links) < XL_LABEL_LINKS:
        raise SystemExit(f"only {len(links)} links in {XL_LABEL_MASS_DA} Da")
    slots = [XL_LABEL_FIRST_APEX_S + k * (XL_LABEL_LAST_APEX_S - XL_LABEL_FIRST_APEX_S) / (len(links) - 1)
             for k in range(len(links))]
    rnd.shuffle(slots)

    q = 1.0 - XL_LABEL_2H_ENRICHMENT
    n2h = XL_LABEL_2H_ATOMS
    lower = [math.comb(n2h, j) * q**j * (1 - q) ** (n2h - j) for j in range(n2h + 1)]
    species = []
    for ((sa, ka), (sb, kb)), apex in zip(links, slots):
        masses = [sa.getMonoWeight(), sb.getMonoWeight()]
        formula = sa.getFormula() + sb.getFormula() + light
        dist = formula.getIsotopeDistribution(p.CoarseIsotopePatternGenerator(XL_LABEL_ISOTOPES))
        natural = [c.getIntensity() for c in dist.getContainer()]
        total = 10 ** rnd.uniform(*XL_LABEL_LOG10_TOTAL)
        for z in XL_LABEL_CHARGES:
            for c in range(2):
                mono = (masses[0] + masses[1] + linker_mass[c]) / z + PROTON
                if mono > XL_LABEL_MAX_MZ:
                    continue
                if c == 0:
                    peaks = [(mono + i * 1.0033548 / z, e) for i, e in enumerate(natural)]
                else:
                    peaks = [(mono - j * D_H / z + i * 1.0033548 / z, e * w)
                             for j, w in enumerate(lower) for i, e in enumerate(natural)]
                norm = sum(w for _, w in peaks)
                scale = total * (XL_LABEL_RATIO if c == 1 else 1.0) / norm / len(XL_LABEL_CHARGES)
                triggered = rnd.random() < XL_LABEL_TRIGGER_PROBABILITY
                species.append(dict(
                    seqs=(sa, sb), sites=(ka, kb), masses=masses, linker=linker_mass[c], z=z, mono=mono,
                    peaks=[(mz, w * scale) for mz, w in peaks],
                    apex=apex + (XL_LABEL_RT_SHIFT_S if c == 1 else 0.0), triggered=triggered,
                ))

    end = XL_LABEL_LAST_APEX_S + MBR_TAIL_S
    scan = 1
    spectra = []
    t = 0.0
    while t <= end:
        ms1 = p.MSSpectrum()
        ms1.setMSLevel(1)
        ms1.setRT(t)
        ms1.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
        ms1.setType(p.SpectrumSettings.SpectrumType.CENTROID)
        peaks = [
            (rnd.uniform(350.0, 1700.0), XL_LABEL_DETECTION_THRESHOLD * math.exp(rnd.uniform(*XL_LABEL_BACKGROUND_LOG)))
            for _ in range(XL_LABEL_BACKGROUND_PEAKS)
        ]
        for sp in species:
            g = math.exp(-0.5 * ((t - sp["apex"]) / MBR_SIGMA_S) ** 2)
            if g < 1e-3:
                continue
            for mz, it in sp["peaks"]:
                peaks.append((mz, it * g))
        peaks.sort()
        merged = []
        for mz, it in peaks:
            if merged and mz - merged[-1][0] < merged[-1][0] * XL_LABEL_RESOLUTION:
                pm, pi = merged[-1]
                merged[-1] = ((pm * pi + mz * it) / (pi + it), pi + it)
            else:
                merged.append((mz, it))
        recorded = []
        for mz, it in merged:
            it *= math.exp(rnd.gauss(0.0, XL_LABEL_INTENSITY_NOISE))
            if it >= XL_LABEL_DETECTION_THRESHOLD * math.exp(rnd.gauss(0.0, XL_LABEL_DETECTION_NOISE)):
                recorded.append((mz, it))
        ms1.set_peaks(([mz for mz, _ in recorded], [it for _, it in recorded]))
        spectra.append(ms1)
        scan += 1
        j = 0
        for sp in species:
            trigger = sp["apex"] - MS2_BEFORE_APEX_S
            if not sp["triggered"] or not (t <= trigger < t + 1.0):
                continue
            j += 1
            ms2 = p.MSSpectrum()
            ms2.setMSLevel(2)
            ms2.setRT(t + 0.05 * j)
            ms2.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan}")
            ms2.setType(p.SpectrumSettings.SpectrumType.CENTROID)
            pre = p.Precursor()
            pre.setMZ(sp["mono"])
            pre.setCharge(sp["z"])
            pre.setIntensity(sp["peaks"][0][1])
            pre.setIsolationWindowLowerOffset(0.7)
            pre.setIsolationWindowUpperOffset(0.7)
            pre.setActivationMethods({hcd_activation()})
            ms2.setPrecursors([pre])
            frag = xl_fragments(sp["seqs"], sp["sites"], sp["masses"], sp["linker"], sp["z"])
            ms2.set_peaks(([mz for mz, _ in frag], [it for _, it in frag]))
            spectra.append(ms2)
            scan += 1
        t += 1.0

    exp.setSpectra(spectra)
    tmp = path[:-3]
    opts = p.PeakFileOptions()
    opts.setIntensity32Bit(True)
    opts.setCompression(True)
    f = p.MzMLFile()
    f.setOptions(opts)
    f.store(tmp, exp)
    with open(tmp, "rb") as src, gzip.open(path, "wb", compresslevel=9) as dst:
        shutil.copyfileobj(src, dst)
    os.remove(tmp)
    n_ms2 = sum(1 for x in species if x["triggered"])
    print(f"wrote {path}: {len(spectra)} spectra, {len(links)} links, {len(species)} channel ions, {n_ms2} triggered")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="test-fixtures")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--mbr", action="store_true", help="write the three MBR runs only")
    mode.add_argument("--silac", action="store_true", help="write the two SILAC runs only")
    mode.add_argument("--dimethyl", action="store_true", help="write the dimethyl triplex run only")
    mode.add_argument("--xl-label", action="store_true", help="write the labelled cross-link run only")
    args = ap.parse_args()
    if args.xl_label:
        make_xl_label_run(os.path.join(args.out, "BSA.fasta"), os.path.join(args.out, "xl_label_run1.mzML.gz"))
        return
    if args.dimethyl:
        precursors = mbr_precursors(os.path.join(args.out, "BSA.fasta"))
        make_dimethyl_run(precursors, os.path.join(args.out, "dimethyl_run1.mzML.gz"))
        return
    if args.silac:
        precursors = mbr_precursors(os.path.join(args.out, "BSA.fasta"))
        for run in range(len(SILAC_WARPS)):
            make_silac_run(run, precursors, os.path.join(args.out, f"silac_run{run + 1}.mzML.gz"))
        return
    if args.mbr:
        precursors = mbr_precursors(os.path.join(args.out, "BSA.fasta"))
        for run in range(len(MBR_WARPS)):
            make_mbr_run(run, precursors, os.path.join(args.out, f"mbr_run{run + 1}.mzML.gz"))
        return
    make_run(False, os.path.join(args.out, "lfq_synthetic.mzML.gz"))
    make_run(True, os.path.join(args.out, "tmt10_synthetic.mzML.gz"))


if __name__ == "__main__":
    main()
