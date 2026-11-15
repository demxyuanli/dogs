//! NotesTool control flow (`XCAFDoc_NotesTool.cxx`).

use super::super::attrs::note::NoteData;
use super::super::document_tool::DocumentTool;
use super::super::graph_node::{link_graph, unlink_graph};
use super::super::guids::NOTE_REF_GUID;
use super::super::label::{LabelId, XcafDocument};

pub const NOTES_TOOL_ID: &str = "8F8174B1-6125-47a0-B357-61BD2D89380C";

const NOTES_ROOT: i32 = 1;
const ANNOTATED_ITEMS_ROOT: i32 = 2;

/// Notes section tool.
#[derive(Debug, Clone)]
pub struct NotesTool {
    pub base: usize,
}

impl NotesTool {
    pub fn get_id() -> &'static str {
        NOTES_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::notes_label(doc, access);
        // Ensure child roots (`GetNotesLabel` / `GetAnnotatedItemsLabel`).
        let _ = doc.find_child(base, NOTES_ROOT, true);
        let _ = doc.find_child(base, ANNOTATED_ITEMS_ROOT, true);
        Self { base }
    }

    pub fn get_notes_label(&self, doc: &XcafDocument) -> LabelId {
        doc.find_child_ro(self.base, NOTES_ROOT)
    }

    pub fn get_annotated_items_label(&self, doc: &XcafDocument) -> LabelId {
        doc.find_child_ro(self.base, ANNOTATED_ITEMS_ROOT)
    }

    pub fn nb_notes(&self, doc: &XcafDocument) -> usize {
        self.get_notes(doc).len()
    }

    pub fn nb_annotated_items(&self, doc: &XcafDocument) -> usize {
        self.get_annotated_items(doc).len()
    }

    pub fn get_notes(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(root) = self.get_notes_label(doc) else {
            return Vec::new();
        };
        let Some(r) = doc.get(root) else {
            return Vec::new();
        };
        r.children
            .iter()
            .copied()
            .filter(|&c| doc.get(c).and_then(|l| l.note.as_ref()).is_some())
            .collect()
    }

    pub fn get_annotated_items(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(root) = self.get_annotated_items_label(doc) else {
            return Vec::new();
        };
        doc.get(root)
            .map(|r| r.children.clone())
            .unwrap_or_default()
    }

    /// Create a comment note under the notes root.
    pub fn create_comment(
        &self,
        doc: &mut XcafDocument,
        user: &str,
        time: &str,
        text: &str,
    ) -> usize {
        let root = doc
            .find_child(self.base, NOTES_ROOT, true)
            .expect("notes root");
        let lab = doc.new_child(root);
        if let Some(l) = doc.get_mut(lab) {
            l.note = Some(NoteData::comment(user, time, text));
            l.alive = true;
        }
        lab
    }

    pub fn create_balloon(
        &self,
        doc: &mut XcafDocument,
        user: &str,
        time: &str,
        text: &str,
    ) -> usize {
        let root = doc
            .find_child(self.base, NOTES_ROOT, true)
            .expect("notes root");
        let lab = doc.new_child(root);
        if let Some(l) = doc.get_mut(lab) {
            l.note = Some(NoteData::balloon(user, time, text));
            l.alive = true;
        }
        lab
    }

    pub fn create_bin_data(
        &self,
        doc: &mut XcafDocument,
        user: &str,
        time: &str,
        title: &str,
        mime: &str,
        data: Vec<u8>,
    ) -> usize {
        let root = doc
            .find_child(self.base, NOTES_ROOT, true)
            .expect("notes root");
        let lab = doc.new_child(root);
        if let Some(l) = doc.get_mut(lab) {
            l.note = Some(NoteData::bin_data(user, time, title, mime, data));
            l.alive = true;
        }
        lab
    }

    /// Annotate an item label with a note (`AddNote` path via GraphNode).
    pub fn add_note(&self, doc: &mut XcafDocument, note_l: usize, item_l: usize) {
        let annotated_root = doc
            .find_child(self.base, ANNOTATED_ITEMS_ROOT, true)
            .expect("annotated root");
        // Annotated item ref child under annotated root (simplified AssemblyItemRef).
        let item_ref = doc.new_child(annotated_root);
        if let Some(l) = doc.get_mut(item_ref) {
            l.shape_ref = Some(item_l);
            l.alive = true;
        }
        link_graph(&mut doc.labels, note_l, item_ref, NOTE_REF_GUID);
        if let Some(n) = doc.get_mut(note_l) {
            if !n.note_users.contains(&item_l) {
                n.note_users.push(item_l);
            }
        }
        if let Some(i) = doc.get_mut(item_l) {
            if !i.note_links.contains(&note_l) {
                i.note_links.push(note_l);
            }
        }
    }

    pub fn get_notes_of_item(&self, doc: &XcafDocument, item_l: usize) -> Vec<usize> {
        doc.get(item_l)
            .map(|l| l.note_links.clone())
            .unwrap_or_default()
    }

    pub fn is_annotated_item(&self, doc: &XcafDocument, item_l: usize) -> bool {
        !self.get_notes_of_item(doc, item_l).is_empty()
    }

    /// `RemoveNote` (`cxx:617-658`).
    pub fn remove_note(
        &self,
        doc: &mut XcafDocument,
        note_l: usize,
        item_l: usize,
        del_if_orphan: bool,
    ) -> bool {
        unlink_graph(&mut doc.labels, note_l, item_l);
        if let Some(n) = doc.get_mut(note_l) {
            n.note_users.retain(|&u| u != item_l);
        }
        if let Some(i) = doc.get_mut(item_l) {
            i.note_links.retain(|&n| n != note_l);
        }
        if del_if_orphan {
            let orphan = doc
                .get(note_l)
                .map(|l| l.note_users.is_empty())
                .unwrap_or(false);
            if orphan {
                return self.delete_note(doc, note_l);
            }
        }
        true
    }

    pub fn remove_all_notes(
        &self,
        doc: &mut XcafDocument,
        item_l: usize,
        del_if_orphan: bool,
    ) -> bool {
        let notes = self.get_notes_of_item(doc, item_l);
        for n in notes {
            self.remove_note(doc, n, item_l, del_if_orphan);
        }
        true
    }

    /// `DeleteNote` (`cxx:911-933`).
    pub fn delete_note(&self, doc: &mut XcafDocument, note_l: usize) -> bool {
        let users = doc
            .get(note_l)
            .map(|l| l.note_users.clone())
            .unwrap_or_default();
        for u in users {
            if let Some(i) = doc.get_mut(u) {
                i.note_links.retain(|&n| n != note_l);
            }
        }
        if let Some(l) = doc.get_mut(note_l) {
            l.forget_all();
        }
        true
    }

    pub fn delete_all_notes(&self, doc: &mut XcafDocument) -> usize {
        let notes = self.get_notes(doc);
        let n = notes.len();
        for note in notes {
            self.delete_note(doc, note);
        }
        n
    }

    pub fn get_orphan_notes(&self, doc: &XcafDocument) -> Vec<usize> {
        self.get_notes(doc)
            .into_iter()
            .filter(|&n| {
                doc.get(n)
                    .map(|l| l.note_users.is_empty())
                    .unwrap_or(false)
            })
            .collect()
    }

    pub fn nb_orphan_notes(&self, doc: &XcafDocument) -> usize {
        self.get_orphan_notes(doc).len()
    }

    pub fn delete_orphan_notes(&self, doc: &mut XcafDocument) -> usize {
        let orphans = self.get_orphan_notes(doc);
        let n = orphans.len();
        for o in orphans {
            self.delete_note(doc, o);
        }
        n
    }
}
