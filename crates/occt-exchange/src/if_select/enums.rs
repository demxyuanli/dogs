//! IFSelect status / print enums (`IFSelect_ReturnStatus.hxx`,
//! `IFSelect_RemainMode.hxx`, `IFSelect_PrintCount.hxx`, `IFSelect_PrintFail.hxx`,
//! `IFSelect_EditValue.hxx`).

/// `enum IFSelect_ReturnStatus` (`IFSelect_ReturnStatus.hxx:27-34`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ReturnStatus {
    #[default]
    RetVoid,
    RetDone,
    RetError,
    RetFail,
    RetStop,
}

/// `enum IFSelect_RemainMode` (`IFSelect_RemainMode.hxx:20-26`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RemainMode {
    RemainForget,
    RemainCompute,
    RemainDisplay,
    RemainUndo,
}

/// `enum IFSelect_PrintCount` (`IFSelect_PrintCount.hxx:48-58`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PrintCount {
    ItemsByEntity,
    CountByItem,
    ShortByItem,
    ListByItem,
    EntitiesByItem,
    CountSummary,
    GeneralInfo,
    Mapping,
    ResultCount,
}

/// `enum IFSelect_PrintFail` (`IFSelect_PrintFail.hxx:27-30`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PrintFail {
    FailOnly,
    FailAndWarn,
}

/// `enum IFSelect_EditValue` (`IFSelect_EditValue.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EditValue {
    Optional,
    Editable,
    EditProtected,
    EditComputed,
    EditRead,
    EditDynamic,
}
