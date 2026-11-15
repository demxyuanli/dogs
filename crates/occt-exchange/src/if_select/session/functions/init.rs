//! `IFSelect_Functions::Init` (`IFSelect_Functions.cxx:3505-3717`).

use std::sync::OnceLock;

use super::super::act::Act;
use super::dispatch_cmds;
use super::model_cmds;
use super::select_cmds;
use super::session_cmds;

/// `IFSelect_Functions::Init` — full ActFunc / AddFSet command dictionary.
pub fn init() {
    static ONCE: OnceLock<()> = OnceLock::new();
    ONCE.get_or_init(|| {
        // cxx:3513 SetGroup("DE: General")
        Act::set_group("DE: General", "");

        Act::add_func(
            "xstatus",
            "Lists XSTEP Status : Version, System Name ...",
            model_cmds::fun_status,
        );
        Act::add_func(
            "handler",
            "Toggle status catch Handler Error of the session",
            model_cmds::fun_handler,
        );
        Act::add_func(
            "xload",
            "file:string  : Read File -> Load Model",
            model_cmds::fun_xread,
        );
        Act::add_func(
            "xread",
            "file:string  : Read File -> Load Model",
            model_cmds::fun_xread,
        );
        Act::add_func(
            "writeall",
            "file:string  : Write all model (no split)",
            model_cmds::fun_write_all,
        );
        Act::add_func(
            "writesel",
            "file:string sel:Selection : Write Selected (no split)",
            model_cmds::fun_write_sel,
        );
        Act::add_func(
            "writeent",
            "file:string  n1ent n2ent...:integer : Write Entite(s) (no split)",
            model_cmds::fun_write_ent,
        );
        Act::add_func(
            "writent",
            "file:string  n1ent n2ent...:integer : Write Entite(s) (no split)",
            model_cmds::fun_write_ent,
        );
        Act::add_func(
            "elabel",
            "nument:integer   : Displays Label Model of an entity",
            model_cmds::fun_elabel,
        );
        Act::add_func(
            "enum",
            "label:string  : Displays entities n0.s of which Label Model ends by..",
            model_cmds::fun_enum,
        );

        Act::add_func(
            "listtypes",
            "List nb entities per type. Optional selection name  else all model",
            model_cmds::fun_list_types,
        );
        Act::add_func("count", "Count : counter [selection]", model_cmds::fun_count);
        Act::add_func(
            "listcount",
            "List Counted : counter [selection [nument]]",
            model_cmds::fun_count,
        );
        Act::add_func(
            "sumcount",
            "Summary Counted : counter [selection [nument]]",
            model_cmds::fun_count,
        );
        Act::add_func("signtype", "Sign Type [newone]", model_cmds::fun_sign_type);
        Act::add_func(
            "signcase",
            "signature : displays possible cases",
            model_cmds::fun_sign_case,
        );

        Act::add_func(
            "estatus",
            "ent/nument : displays status of an entity",
            model_cmds::fun_estatus,
        );
        Act::add_func(
            "data",
            "Data (DumpModel); whole help : data tout court",
            model_cmds::fun_data,
        );
        Act::add_func(
            "entity",
            "give n0 ou id of entity [+ level]",
            model_cmds::fun_dump_ent,
        );
        Act::add_func(
            "signature",
            "signature name + n0/ident entity",
            model_cmds::fun_sign,
        );
        Act::add_func(
            "queryparent",
            " give 2 n0s/labels of entities : dad son",
            model_cmds::fun_query_parent,
        );

        Act::add_func(
            "dumpshare",
            "Dump Share (dispatches, IntParams)",
            session_cmds::fun_dump_share,
        );
        Act::add_func(
            "listitems",
            "List Items [label else all]  ->Type,Label[,Name]",
            session_cmds::fun_list_items,
        );
        Act::add_fset(
            "integer",
            "value:integer : cree un IntParam",
            session_cmds::fun_integer,
        );
        Act::add_func(
            "setint",
            "name:IntParam   newValue:integer  : Change valeur IntParam",
            session_cmds::fun_set_int,
        );
        Act::add_fset(
            "text",
            "value:string  : cree un TextParam",
            session_cmds::fun_text,
        );
        Act::add_func(
            "settext",
            "Name:TextParam  newValue:string   : Change valeur TextParam",
            session_cmds::fun_set_text,
        );
        Act::add_func(
            "dumpsel",
            "Dump Selection followed by Name of Selection to dump",
            session_cmds::fun_dump_sel,
        );
        Act::add_func(
            "evalsel",
            "name:Selection [num/sel]  : Evalue une Selection",
            session_cmds::fun_give_list,
        );
        Act::add_func(
            "givelist",
            "num/sel [num/sel ...]  : Evaluates GiveList",
            session_cmds::fun_give_list,
        );
        Act::add_func(
            "giveshort",
            "num/sel [num/sel ...]  : GiveList in short form",
            session_cmds::fun_give_list,
        );
        Act::add_func(
            "givepointed",
            "num/sel [num/sel ...]  : GiveList to fill a SelectPointed",
            session_cmds::fun_give_list,
        );
        Act::add_func(
            "makelist",
            "listname [givelist] : Makes a List(SelectPointed) from GiveList",
            session_cmds::fun_give_list,
        );
        Act::add_func(
            "givecount",
            "num/sel [num/sel ...]  : Counts GiveList",
            session_cmds::fun_give_count,
        );
        Act::add_fset(
            "selsuite",
            "sel sel ...  : Creates a SelectSuite",
            session_cmds::fun_sel_suite,
        );
        Act::add_func(
            "clearitems",
            "Clears all items (selections, dispatches, etc)",
            session_cmds::fun_clear_items,
        );
        Act::add_func(
            "cleardata",
            "mode:a-g-c-p  : Clears all or some data (model, check...)",
            session_cmds::fun_clear_data,
        );

        Act::add_func(
            "itemlabel",
            "xxx xxx : liste items having this label",
            session_cmds::fun_item_label,
        );
        Act::add_func(
            "xsave",
            "filename:string  : sauve items-session",
            session_cmds::fun_save_session,
        );
        Act::add_func(
            "xrestore",
            "filename:string  : restaure items-session",
            session_cmds::fun_restore_session,
        );
        Act::add_func(
            "param",
            "[-p Pattern] - displays all parameters or filtered by pattern;\n\
             par_name - displays parameter;\n\
             par_name par_value - changes parameter's value",
            session_cmds::fun_param,
        );

        Act::add_func(
            "sentfiles",
            "Lists files sent from last Load",
            session_cmds::fun_sent_files,
        );
        Act::add_func(
            "fileprefix",
            "prefix:string    : definit File Prefix",
            session_cmds::fun_file_prefix,
        );
        Act::add_func(
            "fileext",
            "extent:string    : definit File Extension",
            session_cmds::fun_file_ext,
        );
        Act::add_func(
            "fileroot",
            "disp:Dispatch  root:string  : definit File Root sur un Dispatch",
            session_cmds::fun_file_root,
        );
        Act::add_func(
            "filedef",
            "defroot:string   : definit File DefaultRoot",
            session_cmds::fun_file_def,
        );
        Act::add_func(
            "evalfile",
            "Evaluation du FileNaming et memorisation",
            session_cmds::fun_eval_file,
        );
        Act::add_func(
            "clearfile",
            "Efface la liste d'EvalFile",
            session_cmds::fun_clear_file,
        );
        Act::add_func(
            "xsplit",
            "[disp:Dispatch  sinon tout]  : Split, la grande affaire !",
            session_cmds::fun_xsplit,
        );
        Act::add_func(
            "remaining",
            "options... : Remaining Entities, help complet par  remaining ?",
            session_cmds::fun_remaining,
        );
        Act::add_func(
            "setcontent",
            "sel:Selection mode:k ou r  : Restreint contenu du modele",
            session_cmds::fun_set_content,
        );

        Act::add_func(
            "listmodif",
            "List Final Modifiers",
            dispatch_cmds::fun_list_modif,
        );
        Act::add_func(
            "dumpmodif",
            "modif:Modifier  : Affiche le Statut d'un Modifier",
            dispatch_cmds::fun_dump_modif,
        );
        Act::add_func(
            "modifsel",
            "modif:Modifier [sel:Selection]  : Change/Cancel Selection of Modifier",
            dispatch_cmds::fun_modif_sel,
        );
        Act::add_func(
            "setapplied",
            "modif:Modifier [name:un item sinon sortie fichier]  : Applique un Modifier",
            dispatch_cmds::fun_set_applied,
        );
        Act::add_func(
            "resetapplied",
            "modif:Modifier  : Remove a Modifier from file output",
            dispatch_cmds::fun_reset_applied,
        );
        Act::add_func(
            "modifmove",
            "modif:Modifier M(model)/F(file) avant,apres:integer  : Deplace un Modifier (sortie fichier)",
            dispatch_cmds::fun_modif_move,
        );

        Act::add_func(
            "dispsel",
            "disp:Dispatch sel:Selection  -> Final Selection of Dispatch",
            dispatch_cmds::fun_disp_sel,
        );
        Act::add_fset("dispone", "cree DispPerOne", dispatch_cmds::fun_disp_one);
        Act::add_fset("dispglob", "cree DispGlobal", dispatch_cmds::fun_disp_glob);
        Act::add_fset(
            "dispcount",
            "count:IntParam  : cree DispPerCount",
            dispatch_cmds::fun_disp_count,
        );
        Act::add_fset(
            "dispfile",
            "files:IntParam  : cree DispPerFiles",
            dispatch_cmds::fun_disp_files,
        );
        Act::add_fset(
            "dispsign",
            "sign:Signature  : cree DispPerSignature",
            dispatch_cmds::fun_disp_sign,
        );
        Act::add_func(
            "dumpdisp",
            "disp:Dispatch   : Affiche le Statut d'un Dispatch",
            dispatch_cmds::fun_dump_disp,
        );

        Act::add_func(
            "xremove",
            "nom  : Remove a Control Item from the Session",
            dispatch_cmds::fun_xremove,
        );
        Act::add_func(
            "evaldisp",
            "mode=[0-3]  disp:Dispatch  : Evaluates one or more Dispatch(es)",
            dispatch_cmds::fun_eval_disp,
        );
        Act::add_func(
            "evaladisp",
            "mode=[0-3]  disp:Dispatch [givelist]  : Evaluates a Dispatch (on a GiveList)",
            dispatch_cmds::fun_eval_a_disp,
        );
        Act::add_func(
            "writedisp",
            "filepattern  disp:Dispatch [givelist]  : Writes Entities by Splitting by a Dispatch",
            dispatch_cmds::fun_write_disp,
        );
        Act::add_func(
            "evalcomplete",
            "Complete Evaluation of the Distribution",
            dispatch_cmds::fun_eval_complete,
        );

        Act::add_func(
            "runcheck",
            "affiche LastRunCheckList (write,modif)",
            dispatch_cmds::fun_run_check,
        );
        Act::add_func(
            "runtranformer",
            "transf:Transformer  : Applique un Transformer",
            dispatch_cmds::fun_run_transformer,
        );
        Act::add_fset(
            "copy",
            "cree TransformStandard, option Copy, vide",
            dispatch_cmds::fun_copy,
        );
        Act::add_fset(
            "onthespot",
            "cree TransformStandard, option OntheSpot, vide",
            dispatch_cmds::fun_on_the_spot,
        );
        Act::add_func(
            "runcopy",
            "modif:ModelModifier [givelist] : Run <modif> via TransformStandard option Copy",
            dispatch_cmds::fun_run_modif,
        );
        Act::add_func(
            "runonthespot",
            "modif:ModelModifier [givelist] : Run <modif> via TransformStandard option OnTheSpot",
            dispatch_cmds::fun_run_modif,
        );
        Act::add_fset(
            "reorder",
            "[f ou t] reordonne le modele",
            dispatch_cmds::fun_reorder,
        );

        Act::add_func(
            "toggle",
            "sel:Selection genre Extract  : Toggle Direct/Reverse",
            select_cmds::fun_toggle,
        );
        Act::add_func(
            "input",
            "sel:Selection genre Deduct ou Extract  input:Selection  : Set Input",
            select_cmds::fun_input,
        );
        Act::add_fset(
            "modelroots",
            "cree SelectModelRoots",
            select_cmds::fun_model_roots,
        );
        Act::add_fset(
            "range",
            "options... : create SelectRange ...; simply for help",
            select_cmds::fun_range,
        );
        Act::add_fset(
            "roots",
            "cree SelectRoots (local roots)",
            select_cmds::fun_roots,
        );
        Act::add_fset("shared", "cree SelectShared", select_cmds::fun_shared);
        Act::add_fset(
            "diff",
            "[main:Selection diff:Selection]  : cree SelectDiff",
            select_cmds::fun_diff,
        );
        Act::add_func(
            "selmain",
            "sel:Selection genre Control  main:Selection  : Set Main Input",
            select_cmds::fun_sel_main,
        );
        Act::add_func(
            "selsecond",
            "sel:Selection genre Control  sec:Selection   : Set Second Input",
            select_cmds::fun_sel_second,
        );
        Act::add_fset(
            "modelall",
            "cree SelectModelAll",
            select_cmds::fun_model_all,
        );
        Act::add_func(
            "seladd",
            "sel:Selection genre Combine  input:Selection  : Add Selection",
            select_cmds::fun_sel_add,
        );
        Act::add_func(
            "selrem",
            "sel:Selection genre Combine  input:Selection  : Remove Selection",
            select_cmds::fun_sel_rem,
        );
        Act::add_fset(
            "number",
            "num:IntParam  : Cree SelectEntityNumber",
            select_cmds::fun_number,
        );

        Act::add_fset(
            "union",
            "cree SelectUnion (vide), cf aussi combadd, combrem",
            select_cmds::fun_union,
        );
        Act::add_fset(
            "intersect",
            "cree SelectIntersection (vide), cf aussi combadd, combrem",
            select_cmds::fun_intersect,
        );
        Act::add_fset(
            "typexact",
            "type:string  : cree SelectTextType Exact",
            select_cmds::fun_type_exact,
        );
        Act::add_fset(
            "errors",
            "cree SelectErrorEntities (from file)",
            select_cmds::fun_errors,
        );
        Act::add_fset(
            "unknown",
            "cree SelectUnknownEntities",
            select_cmds::fun_unknown,
        );
        Act::add_fset("sharing", "cree SelectSharing", select_cmds::fun_sharing);
        Act::add_fset(
            "typecontain",
            "type:string  : cree SelectTextType Contains",
            select_cmds::fun_type_contain,
        );
        Act::add_fset(
            "pointed",
            "cree SelectPointed [num/sel num/sel]",
            select_cmds::fun_pointed,
        );
        Act::add_func(
            "setpointed",
            "sel:SelectPointed  : edit SelectPointed. simply for help",
            select_cmds::fun_set_pointed,
        );
        Act::add_func(
            "setlist",
            "sel:SelectPointed  : edit SelectPointed. simply for help",
            select_cmds::fun_set_pointed,
        );
        Act::add_fset(
            "incorrect",
            "cree SelectIncorrectEntities (computed)",
            select_cmds::fun_incorrect,
        );

        Act::add_fset(
            "signsel",
            "sign:Signature|cnt:Counter text:string [e(D)|c] : cree SelectSignature",
            select_cmds::fun_sign_sel,
        );
        Act::add_fset(
            "signcounter",
            "sign:Signature : cree SignCounter",
            select_cmds::fun_sign_counter,
        );
        Act::add_fset(
            "nbselected",
            "applied:Selection : cree GraphCounter(=NbSelected)",
            select_cmds::fun_nb_selected,
        );

        Act::add_func(
            "editlist",
            "editor or editform : lists defs + values",
            select_cmds::fun_edit_list,
        );
        Act::add_func(
            "editvalue",
            "editform paramname [newval or .] : lists-changes a value",
            select_cmds::fun_edit_value,
        );
        Act::add_func(
            "editclear",
            "editform [paramname] : clears edition on all or one param",
            select_cmds::fun_edit_clear,
        );
        Act::add_func(
            "editload",
            "editform [entity-id] : loads from model or an entity",
            select_cmds::fun_edit_load,
        );
        Act::add_func(
            "editapply",
            "editform [keep] : applies on loaded data",
            select_cmds::fun_edit_apply,
        );
    });
}
