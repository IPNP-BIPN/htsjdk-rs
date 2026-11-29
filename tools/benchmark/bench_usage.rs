//! CPU and peak RSS for the benchmark binaries, the twin of `tools/benchmark/Usage.java`.
//!
//! Both sides read the same Linux counters, so the two columns are one measurement: process CPU
//! (user + sys, every thread) from `/proc/self/stat`, and the resident high-water mark from
//! `/proc/self/status` after resetting it through `/proc/self/clear_refs`. Off Linux every reading is
//! zero, which the runner prints as zero rather than as a number.

/// What the timed runs of one operation cost, summed over the runs (CPU) or maxed (RSS).
#[derive(Debug, Default)]
pub struct Usage {
    pub cpu_secs: f64,
    pub peak_rss_kb: u64,
}

fn cpu_secs() -> f64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    // The command name can hold spaces; the fields after its closing parenthesis cannot.
    let fields: Vec<&str> = stat
        .rsplit_once(')')
        .map_or("", |(_, rest)| rest)
        .split_whitespace()
        .collect();
    // utime and stime are fields 14 and 15 of the whole line, 12 and 13 after the name.
    let ticks: u64 = [11, 12]
        .iter()
        .filter_map(|&i| fields.get(i).and_then(|f| f.parse::<u64>().ok()))
        .sum();
    ticks as f64 / 100.0 // shortcut: assumes CLK_TCK = 100, which every Linux build here has
}

fn hwm_kb() -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .unwrap_or_default()
        .lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .and_then(|v| v.trim().trim_end_matches("kB").trim().parse().ok())
        .unwrap_or(0)
}

impl Usage {
    /// Resets the high-water mark and answers the CPU so far; pass it to [`Usage::end`].
    pub fn begin() -> f64 {
        let _ = std::fs::write("/proc/self/clear_refs", "5");
        cpu_secs()
    }

    pub fn end(&mut self, began: f64) {
        self.cpu_secs += cpu_secs() - began;
        self.peak_rss_kb = self.peak_rss_kb.max(hwm_kb());
    }

    /// The line the runner reads: `rust_<op>_usage cpu_secs=<per run> peak_rss_kb=<max>`.
    pub fn print(&self, name: &str, reps: usize) {
        println!(
            "rust_{name}_usage cpu_secs={:.3} peak_rss_kb={}",
            self.cpu_secs / reps.max(1) as f64,
            self.peak_rss_kb
        );
    }
}
