//! FEA IGESAppli Tools: Node, FiniteElement, Nodal*, ElementResults.

use super::super::entities::{
    AppliEntity, ElementResultItem, ElementResults, FiniteElement, NodalConstraint,
    NodalDisplAndRot, NodalDisplNode, NodalResults, Node,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_real, emit_text, emit_xyz, push_opt, push_opts};

/// CN 12. `IGESAppli_ToolNode::ReadOwnParams` (`cxx:38-61`).
pub fn read_node(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let coordinates = pr.read_xyz()?;
    let system = if pr.defined_else_skip() {
        pr.read_entity(true)?
    } else {
        None
    };
    Ok(AppliEntity::Node(Node {
        coordinates,
        system,
    }))
}

pub fn own_shared_node(e: &Node) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.system);
    v
}

pub fn write_node(e: &Node) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_xyz(&mut params, e.coordinates);
    emit_ptr(&mut refs, &mut params, e.system);
    (params, refs)
}

/// CN 3. `IGESAppli_ToolFiniteElement::ReadOwnParams` (`cxx:34-`).
pub fn read_finite_element(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let topology = pr.read_integer()?;
    let nbval = pr.read_integer().unwrap_or(0);
    let mut nodes = Vec::new();
    if nbval > 0 {
        nodes.reserve(nbval as usize);
        for _ in 0..nbval {
            nodes.push(pr.read_entity(true)?);
        }
    }
    let name = pr.read_text().unwrap_or_default();
    Ok(AppliEntity::FiniteElement(FiniteElement {
        topology,
        nodes,
        name,
    }))
}

pub fn own_shared_finite_element(e: &FiniteElement) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.nodes);
    v
}

pub fn write_finite_element(e: &FiniteElement) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.topology);
    emit_int(&mut params, e.nodes.len() as i32);
    for n in &e.nodes {
        emit_ptr(&mut refs, &mut params, *n);
    }
    emit_text(&mut params, &e.name);
    (params, refs)
}

/// CN 9. `IGESAppli_ToolNodalConstraint::ReadOwnParams` (`cxx:34-`).
pub fn read_nodal_constraint(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let num = pr.read_integer().unwrap_or(0);
    let constraint_type = pr.read_integer()?;
    let node = pr.read_entity(true)?;
    let mut tabular_data = Vec::new();
    if num > 0 {
        tabular_data.reserve(num as usize);
        for _ in 0..num {
            tabular_data.push(pr.read_entity(true)?);
        }
    }
    Ok(AppliEntity::NodalConstraint(NodalConstraint {
        constraint_type,
        node,
        tabular_data,
    }))
}

pub fn own_shared_nodal_constraint(e: &NodalConstraint) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.node);
    push_opts(&mut v, &e.tabular_data);
    v
}

pub fn write_nodal_constraint(e: &NodalConstraint) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.tabular_data.len() as i32);
    emit_int(&mut params, e.constraint_type);
    emit_ptr(&mut refs, &mut params, e.node);
    for t in &e.tabular_data {
        emit_ptr(&mut refs, &mut params, *t);
    }
    (params, refs)
}

/// CN 10. `IGESAppli_ToolNodalDisplAndRot::ReadOwnParams` (`cxx:34-`).
pub fn read_nodal_displ_and_rot(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let nbcases_res = pr.read_integer();
    let (cases_ok, nbcases) = match nbcases_res {
        Ok(n) => (true, n),
        Err(_) => (false, 0),
    };
    let mut notes = Vec::new();
    if cases_ok && nbcases > 0 {
        notes.reserve(nbcases as usize);
        for _ in 0..nbcases {
            notes.push(pr.read_entity(true)?);
        }
    }
    let mut nodes = Vec::new();
    if let Ok(nbnodes) = pr.read_integer() {
        if nbnodes > 0 {
            nodes.reserve(nbnodes as usize);
            for _ in 0..nbnodes {
                let node_identifier = pr.read_integer().unwrap_or(0);
                let node = pr.read_entity(true)?;
                let mut translations = Vec::new();
                let mut rotations = Vec::new();
                if cases_ok && nbcases > 0 {
                    translations.reserve(nbcases as usize);
                    rotations.reserve(nbcases as usize);
                    for _ in 0..nbcases {
                        translations.push(pr.read_xyz()?);
                        rotations.push(pr.read_xyz()?);
                    }
                }
                nodes.push(NodalDisplNode {
                    node_identifier,
                    node,
                    translations,
                    rotations,
                });
            }
        }
    }
    Ok(AppliEntity::NodalDisplAndRot(NodalDisplAndRot {
        notes,
        nodes,
    }))
}

pub fn own_shared_nodal_displ_and_rot(e: &NodalDisplAndRot) -> Vec<usize> {
    let mut v = Vec::new();
    push_opts(&mut v, &e.notes);
    for n in &e.nodes {
        push_opt(&mut v, n.node);
    }
    v
}

pub fn write_nodal_displ_and_rot(e: &NodalDisplAndRot) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.notes.len() as i32);
    for n in &e.notes {
        emit_ptr(&mut refs, &mut params, *n);
    }
    emit_int(&mut params, e.nodes.len() as i32);
    for node in &e.nodes {
        emit_int(&mut params, node.node_identifier);
        emit_ptr(&mut refs, &mut params, node.node);
        for (t, r) in node.translations.iter().zip(node.rotations.iter()) {
            emit_xyz(&mut params, *t);
            emit_xyz(&mut params, *r);
        }
    }
    (params, refs)
}

/// CN 11. `IGESAppli_ToolNodalResults::ReadOwnParams` (`cxx:34-`).
pub fn read_nodal_results(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let note = pr.read_entity(true)?;
    let subcase_number = pr.read_integer()?;
    let time = pr.read_real()?;
    let nbval_res = pr.read_integer();
    let (values_ok, nb_values) = match nbval_res {
        Ok(n) => (true, n),
        Err(_) => (false, 0),
    };
    let mut node_identifiers = Vec::new();
    let mut nodes = Vec::new();
    let mut data = Vec::new();
    if let Ok(nbnodes) = pr.read_integer() {
        if nbnodes > 0 {
            node_identifiers.reserve(nbnodes as usize);
            nodes.reserve(nbnodes as usize);
            for _ in 0..nbnodes {
                node_identifiers.push(pr.read_integer().unwrap_or(0));
                nodes.push(pr.read_entity(true)?);
                if values_ok && nb_values > 0 {
                    for _ in 0..nb_values {
                        data.push(pr.read_real().unwrap_or(0.0));
                    }
                }
            }
        }
    }
    Ok(AppliEntity::NodalResults(NodalResults {
        note,
        subcase_number,
        time,
        node_identifiers,
        nodes,
        data,
        nb_values,
    }))
}

pub fn own_shared_nodal_results(e: &NodalResults) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.note);
    push_opts(&mut v, &e.nodes);
    v
}

pub fn write_nodal_results(e: &NodalResults) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, e.note);
    emit_int(&mut params, e.subcase_number);
    emit_real(&mut params, e.time);
    emit_int(&mut params, e.nb_values);
    emit_int(&mut params, e.nodes.len() as i32);
    let nb_values = e.nb_values.max(0) as usize;
    for (i, node) in e.nodes.iter().enumerate() {
        emit_int(
            &mut params,
            e.node_identifiers.get(i).copied().unwrap_or(0),
        );
        emit_ptr(&mut refs, &mut params, *node);
        let base = i * nb_values;
        for j in 0..nb_values {
            emit_real(&mut params, e.data.get(base + j).copied().unwrap_or(0.0));
        }
    }
    (params, refs)
}

/// CN 2. `IGESAppli_ToolElementResults::ReadOwnParams` (`cxx:34-`).
pub fn read_element_results(pr: &mut ParamReader<'_>) -> Result<AppliEntity, String> {
    let note = pr.read_entity(true)?;
    let subcase_number = pr.read_integer()?;
    let time = pr.read_real()?;
    let nb_result_values = pr.read_integer()?;
    let result_report_flag = pr.read_integer()?;
    let num = pr.read_integer().unwrap_or(0);
    let mut elements = Vec::new();
    if num > 0 {
        elements.reserve(num as usize);
        for _ in 0..num {
            let element_identifier = pr.read_integer().unwrap_or(0);
            let element = pr.read_entity(true)?;
            let topology_type = pr.read_integer().unwrap_or(0);
            let nb_layers = pr.read_integer().unwrap_or(0);
            let data_layer_flag = pr.read_integer().unwrap_or(0);
            let nrl = pr.read_integer().unwrap_or(0);
            let mut result_data_locs = Vec::new();
            if nrl > 0 {
                result_data_locs.reserve(nrl as usize);
                for _ in 0..nrl {
                    result_data_locs.push(pr.read_integer().unwrap_or(0));
                }
            }
            let numv = pr.read_integer().unwrap_or(0);
            let mut result_data = Vec::new();
            if numv > 0 {
                result_data.reserve(numv as usize);
                for _ in 0..numv {
                    result_data.push(pr.read_real().unwrap_or(0.0));
                }
            }
            elements.push(ElementResultItem {
                element_identifier,
                element,
                topology_type,
                nb_layers,
                data_layer_flag,
                result_data_locs,
                result_data,
            });
        }
    }
    Ok(AppliEntity::ElementResults(ElementResults {
        note,
        subcase_number,
        time,
        nb_result_values,
        result_report_flag,
        elements,
    }))
}

pub fn own_shared_element_results(e: &ElementResults) -> Vec<usize> {
    let mut v = Vec::new();
    push_opt(&mut v, e.note);
    for item in &e.elements {
        push_opt(&mut v, item.element);
    }
    v
}

pub fn write_element_results(e: &ElementResults) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_ptr(&mut refs, &mut params, e.note);
    emit_int(&mut params, e.subcase_number);
    emit_real(&mut params, e.time);
    emit_int(&mut params, e.nb_result_values);
    emit_int(&mut params, e.result_report_flag);
    emit_int(&mut params, e.elements.len() as i32);
    for item in &e.elements {
        emit_int(&mut params, item.element_identifier);
        emit_ptr(&mut refs, &mut params, item.element);
        emit_int(&mut params, item.topology_type);
        emit_int(&mut params, item.nb_layers);
        emit_int(&mut params, item.data_layer_flag);
        emit_int(&mut params, item.result_data_locs.len() as i32);
        for loc in &item.result_data_locs {
            emit_int(&mut params, *loc);
        }
        emit_int(&mut params, item.result_data.len() as i32);
        for val in &item.result_data {
            emit_real(&mut params, *val);
        }
    }
    (params, refs)
}
