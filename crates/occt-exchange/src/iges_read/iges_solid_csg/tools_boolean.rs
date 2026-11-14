//! Boolean Tree / Selected Component Tools (`IGESSolid_ToolBooleanTree.cxx`,
//! `IGESSolid_ToolSelectedComponent.cxx`).

use super::entities::SolidCsgEntity;
use crate::iges_read::iges_data_iges_model::de_pointer_to_entity;
use crate::iges_read::iges_data_param_reader::ParamReader;

/// Operand pointer that may be stored as a negative DE
/// (`IGESSolid_ToolBooleanTree::WriteOwnParams` sends operands with
/// `negative = true`; `ReadEntity` / `ParamEntity` resolve via EntityNumber).
fn read_signed_entity(pr: &mut ParamReader<'_>) -> Result<Option<usize>, String> {
    let de = pr.read_integer()?;
    if de == 0 {
        return Ok(None);
    }
    de_pointer_to_entity(de.abs())
}

/// CN 2. `IGESSolid_ToolBooleanTree::ReadOwnParams` (`cxx:41-112`).
pub(super) fn read_boolean_tree(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    let length = pr.read_integer()?;
    if length <= 0 {
        return Err("XSTEP: IGESSolid_ToolBooleanTree.cxx:105-108 Length not positive".into());
    }
    let len = length as usize;
    let mut operands = vec![None; len];
    let mut operations = vec![0i32; len];

    // Op. 1-2 : Operands (`cxx:58-71`). Always consumed; stored only when the
    // post-order array is long enough (OCCT `HArray1(1, length)` SetValue
    // throws on a short array — OwnCheck requires length >= 3).
    let op1 = read_signed_entity(pr).unwrap_or(None);
    let op2 = read_signed_entity(pr).unwrap_or(None);
    if len >= 1 {
        operands[0] = op1;
    }
    if len >= 2 {
        operands[1] = op2;
    }

    // Op. 3 -> length-1 : Operand or Operation (`cxx:73-96`).
    for i in 2..len.saturating_sub(1) {
        let intvalue = pr.read_integer()?;
        if intvalue < 0 {
            match ParamReader::entity_from_negative_de(intvalue) {
                Ok(ent) => operands[i] = ent,
                Err(_) => {
                    // `PR.AddFail("Operand : incorrect reference")` (`cxx:85`).
                }
            }
        } else {
            operations[i] = intvalue;
        }
    }

    // Last Op. : Operation (`cxx:97-103`).
    if len >= 1 {
        if let Ok(intvalue) = pr.read_integer() {
            operations[len - 1] = intvalue;
        }
    }

    Ok(SolidCsgEntity::BooleanTree {
        operands,
        operations,
    })
}

/// CN 14. `IGESSolid_ToolSelectedComponent::ReadOwnParams` (`cxx:40-61`).
pub(super) fn read_selected_component(pr: &mut ParamReader<'_>) -> Result<SolidCsgEntity, String> {
    // Type check against `IGESSolid_BooleanTree` is deferred (directory not
    // available while a single record is parsed); pointer kept as-is.
    let boolean_tree = pr.read_entity(true)?;
    let select_point = pr.read_xyz()?;
    Ok(SolidCsgEntity::SelectedComponent {
        boolean_tree,
        select_point,
    })
}
