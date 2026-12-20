//! Logging in umite's format: `YYYY-mm-dd HH:MM:SS [LEVEL] message`.
//! INFO and above go to the log file (or stdout); WARNING and above also to stderr.

use std::fs::File;
use std::io::{self, Write};
use std::sync::Mutex;

pub struct Logger {
    out: Mutex<Box<dyn Write + Send>>,
    stderr_too: bool,
}

impl Logger {
    /// `path`: the log file, or None for stdout.
    pub fn new(path: Option<&str>) -> io::Result<Logger> {
        let out: Box<dyn Write + Send> = match path {
            None | Some("") | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        // when logging to stdout, umite's stderr handler still repeats warnings
        Ok(Logger { out: Mutex::new(out), stderr_too: true })
    }

    fn line(level: &str, msg: &str) -> String {
        format!("{} [{level}] {msg}\n", chrono::Local::now().format("%Y-%m-%d %H:%M:%S"))
    }

    fn emit(&self, level: &str, msg: &str, also_stderr: bool) {
        let l = Self::line(level, msg);
        let mut out = self.out.lock().unwrap_or_else(|e| e.into_inner());
        let _ = out.write_all(l.as_bytes());
        let _ = out.flush();
        if also_stderr && self.stderr_too {
            let _ = io::stderr().write_all(l.as_bytes());
        }
    }

    pub fn info(&self, msg: &str) {
        self.emit("INFO", msg, false);
    }

    pub fn warning(&self, msg: &str) {
        self.emit("WARNING", msg, true);
    }

    pub fn error(&self, msg: &str) {
        self.emit("ERROR", msg, true);
    }
}
