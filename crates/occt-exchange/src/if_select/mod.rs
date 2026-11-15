//! `IFSelect` package (`DataExchange/TKXSBase/IFSelect`).
//!
//! Part A: selection / signature / I/O plugin face / session skeleton.
//! Part B: SessionPilot / Functions / SessionFile / Editor / ModelCopier.
//!
//! `IFSelect.cxx` SaveSession / RestoreSession use SessionFile.

#![allow(dead_code)]

pub mod enums;
pub mod graph;
pub mod interface;
pub mod io;
pub mod model;
pub mod selection;
pub mod session;
pub mod signature;

pub use enums::{EditValue, PrintCount, PrintFail, RemainMode, ReturnStatus};
pub use graph::{EntityId, EntityIterator, GraphView};
pub use interface::{
    BitMap, Category, Check, CheckTool, Cumulate, EntityCluster, EntityHandle, EntityList,
    FileParameter, FloatWriter, IntList, InterfaceCheckIterator, InterfaceEntityIterator,
    LineBuffer, Msg, ParamSet, ParamType, ReportEntity, ShareFlags, ShareTool, Stat, Static,
    StaticKind, UndefinedContent,
};
pub use io::{
    AppliedModifiers, ContextModif, ContextWrite, CopyTool, DispPerCount, DispPerFiles, DispPerOne,
    DispPerSignature, Dispatch, DispatchState, GeneralModifier, GeneralModifierState, IgesWorkLibrary,
    Modifier, PacketList, ShareOut, ShareOutEvaluator, ShareOutResult, SinglePacketResult,
    TransformStandard, Transformer, WorkLibrary,
};
pub use model::{EmptyModel, InterfaceModel, NamedProtocol, Protocol};
pub use selection::{
    SelectCombine, SelectControl, SelectDeduct, SelectDeductState, SelectDiff, SelectEntityNumber,
    SelectErrorEntities, SelectExploreState, SelectExtractState, SelectIntersection,
    SelectModelEntities, SelectModelRoots, SelectPointed, SelectRange, SelectRootComps, SelectRoots,
    SelectShared, SelectSharing, SelectSignature, SelectUnion, SelectUnknownEntities, Selection,
    SelectionIterator,
};
pub use session::{
    Act, Activator, BasicDumper, EditForm, Editor, IntParam, ListEditor, ModelCopier, ParamEditor,
    SessionDumper, SessionFile, SessionPilot, TypedValue, WorkSession,
};
pub use signature::{
    int_value, match_value, GraphCounter, SignCategory, SignCounter, SignType, SignValidity,
    Signature, SignatureBase, SignatureList,
};

/// `IFSelect::SaveSession` (`IFSelect.cxx:20-24`).
pub fn save_session(ws: std::sync::Arc<std::sync::Mutex<WorkSession>>, file: &str) -> bool {
    let mut sf = SessionFile::write_now(ws, file);
    sf.is_done()
}

/// `IFSelect::RestoreSession` (`IFSelect.cxx:26-30`).
pub fn restore_session(ws: std::sync::Arc<std::sync::Mutex<WorkSession>>, file: &str) -> bool {
    let mut sf = SessionFile::for_read(ws);
    sf.read(file) == 0
}
