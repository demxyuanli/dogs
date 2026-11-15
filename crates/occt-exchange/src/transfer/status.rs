//! `Transfer_StatusExec` / `StatusResult` / `UndefMode`, check status, and
//! transfer exceptions (`Transfer_TransferFailure`, `Transfer_TransferDeadLoop`).

/// `Transfer_StatusExec` (`Transfer_StatusExec.hxx`).
#[repr(i32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum StatusExec {
    #[default]
    Initial = 0,
    /// OCCT `Transfer_StatusRun`.
    Run = 1,
    Done = 2,
    Error = 3,
    Loop = 4,
}

/// Alias used by early stubs (`Running` == `Run`).
pub type StatusRunning = StatusExec;

/// `Transfer_StatusResult` (`Transfer_StatusResult.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum StatusResult {
    #[default]
    Void,
    Defined,
    Used,
}

/// `Transfer_UndefMode` (`Transfer_UndefMode.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum UndefMode {
    #[default]
    UndefIgnore,
    UndefFailure,
    UndefContent,
    UndefUser,
}

/// `Interface_CheckStatus` (`Interface_CheckStatus.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum CheckStatus {
    #[default]
    CheckOK,
    CheckWarning,
    CheckFail,
    CheckAny,
    /// Warning or Fail (`Interface_CheckMessage`).
    CheckMessage,
    /// Warning or OK (`Interface_CheckNoFail`).
    CheckNoFail,
    /// Legacy alias kept for early callers (`CheckNo` == `CheckNoFail`).
    CheckNo,
}

/// `Transfer_TransferFailure`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TransferFailure {
    pub message: String,
}

impl TransferFailure {
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl std::fmt::Display for TransferFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for TransferFailure {}

/// `Transfer_TransferDeadLoop` — deprecated in OCCT 7.9; API parity only.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TransferDeadLoop {
    pub message: String,
}

impl TransferDeadLoop {
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl std::fmt::Display for TransferDeadLoop {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for TransferDeadLoop {}

impl From<TransferDeadLoop> for TransferFailure {
    fn from(v: TransferDeadLoop) -> Self {
        TransferFailure::new(v.message)
    }
}
