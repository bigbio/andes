use std::path::{Path, PathBuf};

const UNLIMITED_MIN_BYTES: u64 = 1 << 50;

fn meminfo_available_bytes() -> Option<u64> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
    parse_meminfo_available(&meminfo)
}

fn parse_meminfo_available(meminfo: &str) -> Option<u64> {
    for line in meminfo.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb.saturating_mul(1024));
        }
    }
    None
}

/// What a memory cgroup leaves to this process: a limit and what counts against it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct CgroupRoom {
    limit: u64,
    held: Held,
}

/// What counts against a cgroup's memory limit, in bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Held {
    /// Everything charged to the cgroup but the file pages the kernel can drop.
    Group(u64),
    /// This process's resident memory, where the cgroup's usage cannot be read.
    Process(u64),
}

impl CgroupRoom {
    fn free(self) -> u64 {
        let (Held::Group(held) | Held::Process(held)) = self.held;
        self.limit.saturating_sub(held)
    }

    fn describe(self) -> String {
        let (held, by) = match self.held {
            Held::Group(held) => (held, "everything in the job"),
            Held::Process(held) => (held, "this process"),
        };
        format!(
            "the job's {:.1} GB limit less the {:.1} GB {by} holds",
            gb(self.limit),
            gb(held)
        )
    }
}

/// The files of one cgroup version that hold a level's limits and its usage, and the
/// `memory.stat` keys of the file pages the kernel can drop, the levels below included.
struct CgroupFiles {
    mount: &'static str,
    limits: &'static [&'static str],
    usage: &'static str,
    file_pages: [&'static str; 2],
}

const CGROUP_V2: CgroupFiles = CgroupFiles {
    mount: "/sys/fs/cgroup",
    limits: &["memory.max", "memory.high"],
    usage: "memory.current",
    file_pages: ["inactive_file", "active_file"],
};

const CGROUP_V1: CgroupFiles = CgroupFiles {
    mount: "/sys/fs/cgroup/memory",
    limits: &["memory.limit_in_bytes"],
    usage: "memory.usage_in_bytes",
    file_pages: ["total_inactive_file", "total_active_file"],
};

/// The memory cgroup level with the least room among those this process is in, or `None`
/// outside Linux and where no level has a limit.
fn cgroup_room() -> Option<CgroupRoom> {
    #[cfg(target_os = "linux")]
    {
        let proc_self_cgroup = std::fs::read_to_string("/proc/self/cgroup").ok()?;
        cgroup_room_from(&proc_self_cgroup, process_resident_bytes(), |p| {
            std::fs::read_to_string(p).ok()
        })
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn cgroup_room_from(
    proc_self_cgroup: &str,
    resident: Option<u64>,
    read: impl Fn(&Path) -> Option<String>,
) -> Option<CgroupRoom> {
    proc_self_cgroup
        .lines()
        .filter_map(|line| {
            let mut fields = line.splitn(3, ':');
            let (_, controllers, path) = (fields.next()?, fields.next()?, fields.next()?);
            let files = if controllers.is_empty() {
                &CGROUP_V2
            } else if controllers.split(',').any(|c| c == "memory") {
                &CGROUP_V1
            } else {
                return None;
            };
            least_room_over_chain(files, path, resident, &read)
        })
        .min_by_key(|room| room.free())
}

/// The level with the least room from `cgroup_path` up to the mount.
fn least_room_over_chain<F: Fn(&Path) -> Option<String>>(
    files: &CgroupFiles,
    cgroup_path: &str,
    resident: Option<u64>,
    read: &F,
) -> Option<CgroupRoom> {
    let mount = Path::new(files.mount);
    let leaf = mount.join(cgroup_path.trim_start_matches('/'));
    leaf.ancestors()
        .take_while(|dir| dir.starts_with(mount))
        .filter_map(|dir| level_room(files, dir, resident, read))
        .min_by_key(|room| room.free())
}

fn level_room<F: Fn(&Path) -> Option<String>>(
    files: &CgroupFiles,
    dir: &Path,
    resident: Option<u64>,
    read: &F,
) -> Option<CgroupRoom> {
    let limit = files
        .limits
        .iter()
        .filter_map(|file| parse_limit_value(&read(&dir.join(file))?))
        .min()?;
    let usage = read(&dir.join(files.usage)).and_then(|text| text.trim().parse::<u64>().ok());
    let held = match usage {
        Some(usage) => {
            let stat = read(&dir.join("memory.stat")).unwrap_or_default();
            Held::Group(usage.saturating_sub(file_page_bytes(&stat, files.file_pages)))
        }
        None => Held::Process(resident.unwrap_or(0)),
    };
    Some(CgroupRoom { limit, held })
}

/// The bytes of the `keys` of a `memory.stat` text; a key it lacks counts as none.
fn file_page_bytes(stat: &str, keys: [&str; 2]) -> u64 {
    stat.lines()
        .filter_map(|line| line.split_once(' '))
        .filter(|(key, _)| keys.contains(key))
        .filter_map(|(_, bytes)| bytes.trim().parse::<u64>().ok())
        .fold(0, u64::saturating_add)
}

fn parse_limit_value(raw: &str) -> Option<u64> {
    let text = raw.trim();
    if text.is_empty() || text == "max" {
        return None;
    }
    let bytes: u64 = text.parse().ok()?;
    if bytes == 0 || bytes >= UNLIMITED_MIN_BYTES {
        return None;
    }
    Some(bytes)
}

/// Safety share of the memory free to this process that one chunk's fragment index may
/// take. The rest is left to what a chunk holds besides its index (the candidates it
/// materialises, the vote buffers of each thread, the PSM queues), to allocator slack and to
/// the estimate's error.
const INDEX_CHUNK_BUDGET_SHARE: f64 = 0.4;

/// The memory one chunk's fragment index may take now, in bytes: the memory free to this
/// process (what its cgroups leave, and `MemAvailable`, whichever is lower) times
/// [`INDEX_CHUNK_BUDGET_SHARE`]. `None` where neither can be read.
pub(crate) fn index_chunk_budget() -> Option<u64> {
    index_chunk_budget_from(meminfo_available_bytes(), cgroup_room())
}

fn index_chunk_budget_from(node_available: Option<u64>, room: Option<CgroupRoom>) -> Option<u64> {
    let free = match (node_available, room.map(CgroupRoom::free)) {
        (Some(node), Some(cgroup)) => node.min(cgroup),
        (node, cgroup) => node.or(cgroup)?,
    };
    Some((free as f64 * INDEX_CHUNK_BUDGET_SHARE) as u64)
}

/// Returns the free pages of the heap to the system (glibc `malloc_trim`), so memory freed by a
/// finished stage no longer counts as resident and the next stage's large allocations do not
/// stack on top of it. A no-op on other platforms.
pub(crate) fn release_free_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: malloc_trim only releases free heap memory; it is thread safe.
    unsafe {
        libc::malloc_trim(0);
    }
}

/// The highest process peak read by `mark_stage` before it reset the kernel's peak counter, in
/// bytes; 0 when no mark reset it. The run report's peak memory is never below it.
static PEAK_BEFORE_RESET_BYTES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// The peak resident memory of the process so far, in bytes: `getrusage`'s `ru_maxrss` (KiB on
/// Linux, bytes on macOS), and never below a peak `mark_stage` read before it reset the
/// counter. `None` where `getrusage` is not available or fails.
pub(crate) fn peak_rss_bytes() -> Option<u64> {
    let before = PEAK_BEFORE_RESET_BYTES.load(std::sync::atomic::Ordering::Relaxed);
    rusage_max_rss_bytes().map(|b| b.max(before))
}

#[cfg(unix)]
fn rusage_max_rss_bytes() -> Option<u64> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    // SAFETY: getrusage writes a whole `rusage` into the pointer it is given and reads nothing.
    let rc = unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) };
    if rc != 0 {
        return None;
    }
    // SAFETY: getrusage returned 0, so it filled the struct.
    let max_rss = u64::try_from(unsafe { usage.assume_init() }.ru_maxrss).ok()?;
    Some(if cfg!(target_os = "macos") {
        max_rss
    } else {
        max_rss.saturating_mul(1024)
    })
}

#[cfg(not(unix))]
fn rusage_max_rss_bytes() -> Option<u64> {
    None
}

/// Logs, at debug level (`--verbose`), the resident memory at the end of `stage` and the peak
/// since the previous mark, then resets the kernel's peak counter so the next mark reports
/// its own stage. Reads `/proc/self/status`; does nothing where that file is missing.
pub(crate) fn mark_stage(stage: &str) {
    if !log::log_enabled!(target: "memory", log::Level::Debug) {
        return;
    }
    let Some((rss, hwm)) = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| parse_status_rss_hwm(&s))
    else {
        return;
    };
    PEAK_BEFORE_RESET_BYTES.fetch_max(hwm, std::sync::atomic::Ordering::Relaxed);
    let gb = |b: u64| b as f64 / f64::from(1u32 << 30);
    log::debug!(
        target: "memory",
        "{stage}: resident {:.2} GB, peak since the previous mark {:.2} GB",
        gb(rss),
        gb(hwm)
    );
    let _ = std::fs::write("/proc/self/clear_refs", "5");
}

/// `VmRSS` and `VmHWM` of a `/proc/<pid>/status` text, in bytes.
fn parse_status_rss_hwm(status: &str) -> Option<(u64, u64)> {
    let kb = |key: &str| -> Option<u64> {
        let rest = status.lines().find_map(|l| l.strip_prefix(key))?;
        let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
        Some(kb.saturating_mul(1024))
    };
    Some((kb("VmRSS:")?, kb("VmHWM:")?))
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn process_resident_bytes() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    parse_status_resident(&status)
}

fn parse_status_resident(status: &str) -> Option<u64> {
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmRSS:") {
            let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb.saturating_mul(1024));
        }
    }
    None
}

/// Share of the free memory left to the rest of the process when the rescoring budget is
/// sized automatically: allocator slack, buffers outside the budget and the estimate's error.
const RESCORE_MARGIN_SHARE: f64 = 0.1;

/// Smallest margin left when the rescoring budget is sized automatically.
const RESCORE_MARGIN_MIN_BYTES: u64 = 1 << 30;

/// Allowance assumed when neither the cgroup limit nor `MemAvailable` can be read.
const RESCORE_FALLBACK_BYTES: u64 = 16 << 30;

/// The native rescoring engine's memory limit. `gb` (`--rescore-memory-gb`) is a fixed
/// budget. Without it the engine sizes the budget to the PIN, never above
/// `DEFAULT_RESCORE_MEMORY_GB` nor above the memory free to this process now: what its cgroups
/// leave (when one has a limit) and `MemAvailable`, whichever is lower, less a margin.
pub(crate) fn rescore_memory(gb: Option<u64>, spill_dir: PathBuf) -> output::MemLimit {
    match gb {
        Some(gb) => output::MemLimit {
            bytes: gb.saturating_mul(1 << 30),
            spill_dir,
            sizing: output::Sizing::Cap,
        },
        None => {
            let (bytes, why) = rescore_allowance(meminfo_available_bytes(), cgroup_room());
            output::MemLimit {
                bytes,
                spill_dir,
                sizing: output::Sizing::FitInput {
                    cap: crate::cli::DEFAULT_RESCORE_MEMORY_GB << 30,
                    why,
                },
            }
        }
    }
}

fn gb(bytes: u64) -> f64 {
    bytes as f64 / (1u64 << 30) as f64
}

fn rescore_allowance(node_available: Option<u64>, room: Option<CgroupRoom>) -> (u64, String) {
    let (free, source) = match (node_available, room) {
        (Some(node), Some(room)) if room.free() < node => (room.free(), room.describe()),
        (Some(node), _) => (node, format!("{:.1} GB available on the machine", gb(node))),
        (None, Some(room)) => (room.free(), room.describe()),
        (None, None) => {
            return (
                RESCORE_FALLBACK_BYTES,
                format!(
                    "{:.1} GB assumed, the free memory could not be read",
                    gb(RESCORE_FALLBACK_BYTES)
                ),
            )
        }
    };
    let margin = ((free as f64 * RESCORE_MARGIN_SHARE) as u64).max(RESCORE_MARGIN_MIN_BYTES);
    let bytes = free.saturating_sub(margin);
    (
        bytes,
        format!(
            "{:.1} GB allowed: {source}, less a {:.1} GB margin",
            gb(bytes),
            gb(margin)
        ),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    const GIB: u64 = 1 << 30;

    #[test]
    fn status_rss_and_peak_are_read_in_bytes() {
        let status = "Name:\tandes\nVmHWM:\t  2048 kB\nVmRSS:\t  1024 kB\n";
        assert_eq!(parse_status_rss_hwm(status), Some((1 << 20, 2 << 20)));
        assert_eq!(parse_status_rss_hwm("Name:\tandes\n"), None);
    }

    fn fake_fs(files: &[(&str, &str)]) -> impl Fn(&Path) -> Option<String> {
        let map: HashMap<String, String> = files
            .iter()
            .map(|(k, v)| ((*k).to_string(), (*v).to_string()))
            .collect();
        move |p: &Path| map.get(&p.to_str()?.replace('\\', "/")).cloned()
    }

    fn limit_of(proc_self_cgroup: &str, read: impl Fn(&Path) -> Option<String>) -> Option<u64> {
        cgroup_room_from(proc_self_cgroup, None, read).map(|room| room.limit)
    }

    fn held_by_process(limit: u64, held: u64) -> Option<CgroupRoom> {
        Some(CgroupRoom {
            limit,
            held: Held::Process(held),
        })
    }

    #[test]
    fn what_other_processes_hold_in_a_parent_cgroup_is_not_free() {
        let current = (7 * GIB).to_string();
        let room = cgroup_room_from(
            "0::/job/step\n",
            Some(GIB),
            fake_fs(&[
                ("/sys/fs/cgroup/job/step/memory.max", "max\n"),
                ("/sys/fs/cgroup/job/memory.max", "8589934592\n"),
                ("/sys/fs/cgroup/job/memory.current", &current),
            ]),
        )
        .unwrap();
        assert_eq!(room.held, Held::Group(7 * GIB));
        assert_eq!(room.free(), GIB);
        assert!(room.describe().contains("everything in the job"));
    }

    #[test]
    fn file_pages_the_kernel_can_drop_are_free() {
        let usage = (7 * GIB).to_string();
        let stat = |prefix: &str| {
            format!(
                "anon 1073741824\n{prefix}inactive_file {}\n{prefix}active_file {}\nshmem 5\n",
                4 * GIB,
                GIB
            )
        };
        let (v1, v2) = (stat("total_"), stat(""));
        let room = cgroup_room_from(
            "0::/job\n",
            None,
            fake_fs(&[
                ("/sys/fs/cgroup/job/memory.max", "8589934592\n"),
                ("/sys/fs/cgroup/job/memory.current", &usage),
                ("/sys/fs/cgroup/job/memory.stat", &v2),
            ]),
        );
        assert_eq!(room.map(CgroupRoom::free), Some(6 * GIB));
        let own_pages_only = format!("inactive_file 4096\n{v1}");
        let room = cgroup_room_from(
            "9:memory:/job\n",
            None,
            fake_fs(&[
                (
                    "/sys/fs/cgroup/memory/job/memory.limit_in_bytes",
                    "8589934592\n",
                ),
                ("/sys/fs/cgroup/memory/job/memory.usage_in_bytes", &usage),
                ("/sys/fs/cgroup/memory/job/memory.stat", &own_pages_only),
            ]),
        );
        assert_eq!(room.map(CgroupRoom::free), Some(6 * GIB));
    }

    #[test]
    fn the_level_with_the_least_room_counts_not_the_one_with_the_lowest_limit() {
        let (leaf, parent) = (GIB.to_string(), (15 * GIB).to_string());
        let room = cgroup_room_from(
            "0::/job/step\n",
            Some(GIB),
            fake_fs(&[
                ("/sys/fs/cgroup/job/step/memory.max", "8589934592\n"),
                ("/sys/fs/cgroup/job/step/memory.current", &leaf),
                ("/sys/fs/cgroup/job/memory.max", "17179869184\n"),
                ("/sys/fs/cgroup/job/memory.current", &parent),
            ]),
        )
        .unwrap();
        assert_eq!((room.limit, room.free()), (16 * GIB, GIB));
    }

    #[test]
    fn a_cgroup_whose_usage_cannot_be_read_counts_this_process_only() {
        let room = cgroup_room_from(
            "0::/job\n",
            Some(3 * GIB),
            fake_fs(&[("/sys/fs/cgroup/job/memory.max", "8589934592\n")]),
        )
        .unwrap();
        assert_eq!(Some(room), held_by_process(8 * GIB, 3 * GIB));
        assert_eq!(room.free(), 5 * GIB);
        assert!(room.describe().contains("this process"));
    }

    #[test]
    fn cgroup_v2_numeric_memory_max_is_the_limit() {
        let limit = limit_of(
            "0::/slurm/uid_1000/job_42/step_0\n",
            fake_fs(&[(
                "/sys/fs/cgroup/slurm/uid_1000/job_42/step_0/memory.max",
                "257698037760\n",
            )]),
        );
        assert_eq!(limit, Some(257_698_037_760));
    }

    #[test]
    fn cgroup_v2_max_means_unlimited() {
        let limit = limit_of(
            "0::/user.slice\n",
            fake_fs(&[
                ("/sys/fs/cgroup/user.slice/memory.max", "max\n"),
                ("/sys/fs/cgroup/memory.max", "max\n"),
            ]),
        );
        assert_eq!(limit, None);
    }

    #[test]
    fn cgroup_v2_memory_high_below_memory_max_wins() {
        let limit = limit_of(
            "0::/pod\n",
            fake_fs(&[
                ("/sys/fs/cgroup/pod/memory.max", "8589934592\n"),
                ("/sys/fs/cgroup/pod/memory.high", "4294967296\n"),
            ]),
        );
        assert_eq!(limit, Some(4 * GIB));
    }

    #[test]
    fn cgroup_v1_numeric_limit_in_bytes_is_the_limit() {
        let limit = limit_of(
            "9:memory:/docker/abc123\n5:cpu,cpuacct:/docker/abc123\n",
            fake_fs(&[(
                "/sys/fs/cgroup/memory/docker/abc123/memory.limit_in_bytes",
                "2147483648\n",
            )]),
        );
        assert_eq!(limit, Some(2 * GIB));
    }

    #[test]
    fn cgroup_v1_huge_sentinel_means_unlimited() {
        let limit = limit_of(
            "9:memory:/\n",
            fake_fs(&[(
                "/sys/fs/cgroup/memory/memory.limit_in_bytes",
                "9223372036854771712\n",
            )]),
        );
        assert_eq!(limit, None);
    }

    #[test]
    fn missing_cgroup_files_yield_no_limit() {
        let limit = limit_of("0::/slurm/job_42\n", fake_fs(&[]));
        assert_eq!(limit, None);
    }

    #[test]
    fn malformed_cgroup_value_yields_no_limit() {
        let limit = limit_of(
            "0::/slurm/job_42\n",
            fake_fs(&[("/sys/fs/cgroup/slurm/job_42/memory.max", "not-a-number\n")]),
        );
        assert_eq!(limit, None);
    }

    #[test]
    fn limit_on_a_parent_cgroup_is_found_when_the_leaf_has_none() {
        let limit = limit_of(
            "0::/slurm/uid_1000/job_42/step_0\n",
            fake_fs(&[
                (
                    "/sys/fs/cgroup/slurm/uid_1000/job_42/step_0/memory.max",
                    "max\n",
                ),
                (
                    "/sys/fs/cgroup/slurm/uid_1000/job_42/memory.max",
                    "257698037760\n",
                ),
            ]),
        );
        assert_eq!(limit, Some(257_698_037_760));
    }

    #[test]
    fn the_index_chunk_budget_is_a_share_of_the_memory_free_to_the_process() {
        let share = |free: u64| Some((free as f64 * INDEX_CHUNK_BUDGET_SHARE) as u64);
        assert_eq!(
            index_chunk_budget_from(Some(600 * GIB), held_by_process(64 * GIB, 4 * GIB)),
            share(60 * GIB)
        );
        assert_eq!(
            index_chunk_budget_from(Some(20 * GIB), held_by_process(64 * GIB, 4 * GIB)),
            share(20 * GIB)
        );
        assert_eq!(
            index_chunk_budget_from(Some(16 * GIB), None),
            share(16 * GIB)
        );
        assert_eq!(
            index_chunk_budget_from(None, held_by_process(8 * GIB, 9 * GIB)),
            Some(0)
        );
        assert_eq!(index_chunk_budget_from(None, None), None);
        assert!(share(10 * GIB) < Some(5 * GIB) && share(10 * GIB) > Some(3 * GIB));
    }

    #[test]
    fn rescore_allowance_is_the_tighter_of_job_and_machine_less_a_margin() {
        let (bytes, why) = rescore_allowance(Some(600 * GIB), held_by_process(64 * GIB, 4 * GIB));
        assert_eq!(bytes, 60 * GIB - 6 * GIB);
        assert!(why.contains("limit") && why.contains("holds"), "{why}");

        let (bytes, why) = rescore_allowance(Some(20 * GIB), held_by_process(64 * GIB, 4 * GIB));
        assert_eq!(bytes, 18 * GIB);
        assert!(why.contains("available on the machine"), "{why}");

        let (bytes, _) = rescore_allowance(Some(5 * GIB), None);
        assert_eq!(bytes, 4 * GIB);

        let (bytes, _) = rescore_allowance(None, held_by_process(8 * GIB, 9 * GIB));
        assert_eq!(bytes, 0);

        let (bytes, why) = rescore_allowance(None, None);
        assert_eq!(bytes, RESCORE_FALLBACK_BYTES);
        assert!(why.contains("assumed"), "{why}");
    }

    #[test]
    fn a_fixed_rescore_budget_is_the_flag_in_gib() {
        let m = rescore_memory(Some(3), PathBuf::from("/s"));
        assert_eq!(m.bytes, 3 * GIB);
        assert_eq!(m.sizing, output::Sizing::Cap);
        let m = rescore_memory(None, PathBuf::from("/s"));
        assert!(matches!(m.sizing, output::Sizing::FitInput { .. }));
    }

    #[test]
    fn status_resident_set_is_parsed_as_kilobytes() {
        let text = "Name:\tandes\nVmPeak:\t  900 kB\nVmRSS:\t  2048 kB\n";
        assert_eq!(parse_status_resident(text), Some(2048 * 1024));
        assert_eq!(parse_status_resident("Name: andes\n"), None);
    }

    #[test]
    fn meminfo_available_is_parsed_as_kilobytes() {
        let text = "MemTotal:       672000000 kB\nMemFree:          100 kB\n\
                    MemAvailable:   672103936 kB\n";
        assert_eq!(parse_meminfo_available(text), Some(672_103_936 * 1024));
        assert_eq!(parse_meminfo_available("MemTotal: 1 kB\n"), None);
    }
}
