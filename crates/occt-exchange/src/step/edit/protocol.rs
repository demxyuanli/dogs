//! `STEPEdit` free functions (`STEPEdit.cxx`).

use std::sync::{Arc, Mutex, OnceLock};

use crate::if_select::interface::SharedModelTable;
use crate::if_select::model::{InterfaceModel, NamedProtocol, Protocol};
use crate::if_select::selection::{SelectModelEntities, SelectModelRoots, SelectSignature};
use crate::if_select::signature::{SignType, Signature};

/// `STEPEdit::Protocol` (`cxx:26-37`) — StepAP214 protocol stand-in.
pub fn protocol() -> Arc<dyn Protocol> {
    static PROTO: OnceLock<Arc<NamedProtocol>> = OnceLock::new();
    PROTO
        .get_or_init(|| Arc::new(NamedProtocol::new("step-ap214")))
        .clone()
}

/// `STEPEdit::NewModel` (`cxx:39-44`).
pub fn new_model() -> Arc<dyn InterfaceModel> {
    SharedModelTable::new().as_arc()
}

/// `STEPEdit::SignType` (`cxx:46-58`).
pub fn sign_type() -> Arc<dyn Signature> {
    static SIGN: OnceLock<Arc<dyn Signature>> = OnceLock::new();
    SIGN.get_or_init(|| {
        let _ = protocol();
        Arc::new(SignType::new(false)) as Arc<dyn Signature>
    })
    .clone()
}

/// `STEPEdit::NewSelectSDR` (`cxx:60-66`).
pub fn new_select_sdr() -> SelectSignature {
    let mut sel =
        SelectSignature::with_signature(sign_type(), "SHAPE_DEFINITION_REPRESENTATION", true);
    sel.extract
        .deduct
        .set_input(Some(Arc::new(SelectModelRoots) as Arc<dyn crate::if_select::selection::Selection>));
    sel
}

/// `STEPEdit::NewSelectPlacedItem` (`cxx:68-76`).
pub fn new_select_placed_item() -> SelectSignature {
    let mut sel = SelectSignature::with_signature(
        sign_type(),
        "MAPPED_ITEM|CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        false,
    );
    sel.extract.deduct.set_input(Some(
        Arc::new(SelectModelEntities) as Arc<dyn crate::if_select::selection::Selection>
    ));
    sel
}

/// `STEPEdit::NewSelectShapeRepr` (`cxx:78-85`).
pub fn new_select_shape_repr() -> SelectSignature {
    let mut sel = SelectSignature::with_signature(sign_type(), "SHAPE_REPRESENTATION", false);
    sel.extract.deduct.set_input(Some(
        Arc::new(SelectModelEntities) as Arc<dyn crate::if_select::selection::Selection>
    ));
    sel
}

/// cxx SignType static mutex stand-in.
#[allow(dead_code)]
fn _sign_lock() -> &'static Mutex<()> {
    static M: OnceLock<Mutex<()>> = OnceLock::new();
    M.get_or_init(|| Mutex::new(()))
}
