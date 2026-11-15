//! `STEPConstruct_AP203Context` (`STEPConstruct_AP203Context.cxx`).
//!
//! Default approval / date / person / security roles and InitPart /
//! InitAssembly draft emission for AP203 config_control_design.

use super::part::Part;

/// Role name constants (`InitRoles`).
#[derive(Debug, Clone)]
pub struct Ap203Roles {
    pub approval_role: String,
    pub date_time_role: String,
    pub person_org_role: String,
    pub security_level: String,
}

impl Default for Ap203Roles {
    fn default() -> Self {
        Self {
            approval_role: "approver".into(),
            date_time_role: "classification_date".into(),
            person_org_role: "creator".into(),
            security_level: "unclassified".into(),
        }
    }
}

/// Default approval / datetime / person drafts.
#[derive(Debug, Clone, Default)]
pub struct Ap203Defaults {
    pub approval_status: String,
    pub approval_level: String,
    pub year: i32,
    pub month: i32,
    pub day: i32,
    pub hour: i32,
    pub minute: i32,
    pub second: f64,
    pub zone_hours: i32,
    pub person_last_name: String,
    pub org_name: String,
    pub security_level: String,
}

impl Ap203Defaults {
    pub fn new() -> Self {
        Self {
            approval_status: "not_yet_approved".into(),
            approval_level: String::new(),
            year: 2000,
            month: 1,
            day: 1,
            hour: 0,
            minute: 0,
            second: 0.0,
            zone_hours: 0,
            person_last_name: "unknown".into(),
            org_name: "unknown".into(),
            security_level: "unclassified".into(),
            ..Default::default()
        }
    }
}

/// `STEPConstruct_AP203Context`.
#[derive(Debug, Clone)]
pub struct Ap203Context {
    pub roles: Ap203Roles,
    pub defaults: Ap203Defaults,
    pub drafts: Vec<(String, Vec<String>)>,
    pub approval_id: Option<usize>,
    pub date_time_id: Option<usize>,
    pub person_org_id: Option<usize>,
    pub security_id: Option<usize>,
    pub category_rel_id: Option<usize>,
}

impl Default for Ap203Context {
    fn default() -> Self {
        Self::new()
    }
}

impl Ap203Context {
    pub fn new() -> Self {
        let mut s = Self {
            roles: Ap203Roles::default(),
            defaults: Ap203Defaults::new(),
            drafts: Vec::new(),
            approval_id: None,
            date_time_id: None,
            person_org_id: None,
            security_id: None,
            category_rel_id: None,
        };
        s.init_roles();
        s
    }

    /// `InitRoles` (`cxx:457-`).
    pub fn init_roles(&mut self) {
        self.roles = Ap203Roles::default();
    }

    pub fn clear(&mut self) {
        self.drafts.clear();
        self.approval_id = None;
        self.date_time_id = None;
        self.person_org_id = None;
        self.security_id = None;
        self.category_rel_id = None;
    }

    /// `DefaultApproval` (`cxx:81-94`).
    pub fn default_approval(&mut self) -> usize {
        if let Some(id) = self.approval_id {
            return id;
        }
        let status = self.push(
            "APPROVAL_STATUS",
            vec![quote(&self.defaults.approval_status)],
        );
        let app = self.push(
            "APPROVAL",
            vec![format!("#{status}"), quote(&self.defaults.approval_level)],
        );
        self.approval_id = Some(app);
        app
    }

    /// `DefaultDateAndTime` (`cxx:105+`) — uses stored calendar fields (no OSD).
    pub fn default_date_and_time(&mut self) -> usize {
        if let Some(id) = self.date_time_id {
            return id;
        }
        let date = self.push(
            "CALENDAR_DATE",
            vec![
                self.defaults.year.to_string(),
                self.defaults.day.to_string(),
                self.defaults.month.to_string(),
            ],
        );
        let zone = self.push(
            "COORDINATED_UNIVERSAL_TIME_OFFSET",
            vec![
                self.defaults.zone_hours.to_string(),
                "0".into(),
                ".EXACT.".into(),
            ],
        );
        let time = self.push(
            "LOCAL_TIME",
            vec![
                self.defaults.hour.to_string(),
                self.defaults.minute.to_string(),
                format!("{}", self.defaults.second),
                format!("#{zone}"),
            ],
        );
        let dt = self.push(
            "DATE_AND_TIME",
            vec![format!("#{date}"), format!("#{time}")],
        );
        self.date_time_id = Some(dt);
        dt
    }

    /// `DefaultPersonAndOrganization` residual.
    pub fn default_person_and_organization(&mut self) -> usize {
        if let Some(id) = self.person_org_id {
            return id;
        }
        let person = self.push(
            "PERSON",
            vec![
                "''".into(),
                quote(&self.defaults.person_last_name),
                "''".into(),
                "()".into(),
                "()".into(),
            ],
        );
        let org = self.push(
            "ORGANIZATION",
            vec!["''".into(), quote(&self.defaults.org_name), "''".into()],
        );
        let po = self.push(
            "PERSON_AND_ORGANIZATION",
            vec![format!("#{person}"), format!("#{org}")],
        );
        self.person_org_id = Some(po);
        po
    }

    /// `DefaultSecurityClassificationLevel`.
    pub fn default_security_level(&mut self) -> usize {
        self.push(
            "SECURITY_CLASSIFICATION_LEVEL",
            vec![quote(&self.defaults.security_level)],
        )
    }

    /// `InitPart` (`cxx:478+`) — CC design approval / datetime / person / security around SDR.
    pub fn init_part(&mut self, part: &Part) {
        let Some(sdr) = part.sdr_value() else {
            return;
        };
        let approval = self.default_approval();
        let role_a = self.push(
            "APPROVAL_ROLE",
            vec![quote(&self.roles.approval_role)],
        );
        let _ = self.push(
            "CC_DESIGN_APPROVAL",
            vec![
                format!("#{approval}"),
                format!("(#{sdr})"),
            ],
        );
        let _ = role_a;

        let dt = self.default_date_and_time();
        let role_dt = self.push(
            "DATE_TIME_ROLE",
            vec![quote(&self.roles.date_time_role)],
        );
        let _ = self.push(
            "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT",
            vec![format!("#{dt}"), format!("#{role_dt}"), format!("(#{sdr})")],
        );

        let po = self.default_person_and_organization();
        let role_po = self.push(
            "PERSON_AND_ORGANIZATION_ROLE",
            vec![quote(&self.roles.person_org_role)],
        );
        let _ = self.push(
            "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT",
            vec![format!("#{po}"), format!("#{role_po}"), format!("(#{sdr})")],
        );

        let level = self.default_security_level();
        let sec = self.push(
            "SECURITY_CLASSIFICATION",
            vec!["''".into(), "''".into(), format!("#{level}")],
        );
        self.security_id = Some(sec);
        let _ = self.push(
            "CC_DESIGN_SECURITY_CLASSIFICATION",
            vec![format!("#{sec}"), format!("(#{sdr})")],
        );

        // Product category relationship residual.
        if let Some(prpc) = part.prpc {
            let cat = self.push(
                "PRODUCT_CATEGORY",
                vec!["'part'".into(), "''".into()],
            );
            self.category_rel_id = Some(self.push(
                "PRODUCT_CATEGORY_RELATIONSHIP",
                vec!["''".into(), "''".into(), format!("#{cat}"), format!("#{prpc}")],
            ));
        }
    }

    /// `InitAssembly` (`cxx:560+`) — NAUO classified / approved item drafts.
    pub fn init_assembly(&mut self, nauo: usize) {
        let approval = self.default_approval();
        let _ = self.push(
            "CC_DESIGN_APPROVAL",
            vec![format!("#{approval}"), format!("(#{nauo})")],
        );
        let dt = self.default_date_and_time();
        let role_dt = self.push(
            "DATE_TIME_ROLE",
            vec![quote(&self.roles.date_time_role)],
        );
        let _ = self.push(
            "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT",
            vec![
                format!("#{dt}"),
                format!("#{role_dt}"),
                format!("(#{nauo})"),
            ],
        );
        let po = self.default_person_and_organization();
        let role_po = self.push(
            "PERSON_AND_ORGANIZATION_ROLE",
            vec![quote(&self.roles.person_org_role)],
        );
        let _ = self.push(
            "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT",
            vec![
                format!("#{po}"),
                format!("#{role_po}"),
                format!("(#{nauo})"),
            ],
        );
    }

    /// `InitSecurityRequisites` residual.
    pub fn init_security_requisites(&mut self) {
        let _ = self.default_security_level();
        if self.security_id.is_none() {
            let level = self.default_security_level();
            self.security_id = Some(self.push(
                "SECURITY_CLASSIFICATION",
                vec!["''".into(), "''".into(), format!("#{level}")],
            ));
        }
    }

    /// `InitApprovalRequisites` residual.
    pub fn init_approval_requisites(&mut self) {
        let approval = self.default_approval();
        let dt = self.default_date_and_time();
        let _ = self.push(
            "APPROVAL_DATE_TIME",
            vec![format!("#{dt}"), format!("#{approval}")],
        );
        let po = self.default_person_and_organization();
        let role = self.push(
            "APPROVAL_ROLE",
            vec![quote(&self.roles.approval_role)],
        );
        let _ = self.push(
            "APPROVAL_PERSON_ORGANIZATION",
            vec![format!("#{po}"), format!("#{approval}"), format!("#{role}")],
        );
    }

    /// `Init` from Part (`cxx:332`).
    pub fn init_from_part(&mut self, part: &Part) {
        self.clear();
        self.init_roles();
        self.init_part(part);
        self.init_security_requisites();
        self.init_approval_requisites();
    }

    /// `Init` from NAUO (`cxx:345`).
    pub fn init_from_nauo(&mut self, nauo: usize) {
        self.clear();
        self.init_roles();
        self.init_assembly(nauo);
        self.init_security_requisites();
        self.init_approval_requisites();
    }

    fn push(&mut self, type_name: &str, args: Vec<String>) -> usize {
        self.drafts.push((type_name.to_string(), args));
        self.drafts.len()
    }
}

fn quote(s: &str) -> String {
    format!("'{s}'")
}
