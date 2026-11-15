//! `XCAFDoc_Note` family (`XCAFDoc_Note.cxx`, NoteComment, NoteBalloon, NoteBinData).

/// Base note fields (`XCAFDoc_Note`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct NoteData {
    pub user_name: String,
    pub time_stamp: String,
    pub kind: NoteKind,
    pub comment: Option<String>,
    pub balloon: Option<NoteBalloonData>,
    pub bin_data: Option<NoteBinData>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NoteKind {
    #[default]
    Comment,
    Balloon,
    BinData,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct NoteBalloonData {
    pub comment: String,
    /// Presentation tip point when known.
    pub tip: Option<(f64, f64, f64)>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct NoteBinData {
    pub title: String,
    pub mime_type: String,
    pub data: Vec<u8>,
}

impl NoteData {
    pub fn comment(user: impl Into<String>, time: impl Into<String>, text: impl Into<String>) -> Self {
        Self {
            user_name: user.into(),
            time_stamp: time.into(),
            kind: NoteKind::Comment,
            comment: Some(text.into()),
            balloon: None,
            bin_data: None,
        }
    }

    pub fn balloon(
        user: impl Into<String>,
        time: impl Into<String>,
        text: impl Into<String>,
    ) -> Self {
        Self {
            user_name: user.into(),
            time_stamp: time.into(),
            kind: NoteKind::Balloon,
            comment: None,
            balloon: Some(NoteBalloonData {
                comment: text.into(),
                tip: None,
            }),
            bin_data: None,
        }
    }

    pub fn bin_data(
        user: impl Into<String>,
        time: impl Into<String>,
        title: impl Into<String>,
        mime: impl Into<String>,
        data: Vec<u8>,
    ) -> Self {
        Self {
            user_name: user.into(),
            time_stamp: time.into(),
            kind: NoteKind::BinData,
            comment: None,
            balloon: None,
            bin_data: Some(NoteBinData {
                title: title.into(),
                mime_type: mime.into(),
                data,
            }),
        }
    }
}
