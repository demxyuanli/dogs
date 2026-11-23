/** @canvas
 * title: BRep .brep read/write port
 * description: Phase A/B closed; TDB shade fixed via UpdateParam3d (2026-11-23).
 * icon: hard-drive
 */
import {
  Callout,
  Code,
  Divider,
  Grid,
  H1,
  H2,
  Pill,
  Row,
  Stack,
  Stat,
  Table,
  Text,
  TodoListCard,
  useHostTheme,
} from "cursor/canvas";

const LOC_ROWS: Array<[string, string, string, string]> = [
  ["A", "GeomTools Curve/Curve2d/Surface + GetReal", "~2,482", "occt-geom"],
  ["A", "TopTools LocationSet + ShapeSet", "~901", "occt-gp / topology"],
  ["A", "BRepTools_ShapeSet + Write/Read entry", "~1,520", "occt-topo"],
  ["B", "BinTools ShapeSet + sets + streams + mesh", "~6,400", "occt-topo/bin_tools"],
];

const TASKS = [
  { id: "T001", content: "Scout inventory + LOC", status: "completed" as const },
  { id: "T002", content: "Judge: CurveSet first", status: "completed" as const },
  { id: "T003", content: "P001 GeomTools GetReal + CurveSet", status: "completed" as const },
  { id: "T004", content: "P002 SurfaceSet (Bez/BSpl parked)", status: "completed" as const },
  { id: "T005", content: "P003 Curve2dSet", status: "completed" as const },
  { id: "T006", content: "P004 LocationSet", status: "completed" as const },
  { id: "T007", content: "P005 TopTools_ShapeSet", status: "completed" as const },
  { id: "T008", content: "P006 BRepTools_ShapeSet geometry", status: "completed" as const },
  { id: "T009", content: "P007 BRepTools::Write/Read API", status: "completed" as const },
  { id: "T010b", content: "ASCII G0-RT PASS 6/6", status: "completed" as const },
  { id: "T012d", content: "BinTools ShapeSet + binary G0-RT PASS", status: "completed" as const },
  { id: "T011", content: "WithTriangles mesh tables (Polygon3D/POT/Tri)", status: "completed" as const },
  { id: "T999", content: "Judge ASCII oracle", status: "completed" as const },
  { id: "T012e", content: "Judge binary oracle / Phase B close", status: "completed" as const },
  {
    id: "T017",
    content: "TDB shade: UpdateParam3d IsClosed (not preci); no writer clamp",
    status: "completed" as const,
  },
];

const G0_ROWS: Array<[string, string, string, string]> = [
  ["prim-box", "ascii 8970 / bin 5248", "8/12/6/6/1/1", "PASS"],
  ["prim-cylinder", "ascii 3183 / bin 1782", "2/3/3/3/1/1", "PASS"],
  ["prim-cone", "ascii 2388 / bin 1382", "2/3/2/2/1/1", "PASS"],
  ["prim-sphere", "ascii 1688 / bin 1021", "2/3/1/1/1/1", "PASS"],
  ["prim-torus", "ascii 1822 / bin 1022", "1/2/1/1/1/1", "PASS"],
  ["prim-prism", "ascii 4278 / bin 2289", "8/12/6/6/1/1", "PASS"],
];

const MESH_ROWS: Array<[string, string, string]> = [
  ["TDB.brep (ours)", "with=2170 / tris=60791", "status=4"],
  ["T0M.brep (ours)", "with=1777 / tris=52383", "status=4"],
  ["TDB.stp (OCCT)", "with=2170 / tris=60781", "status=4"],
];

export default function BrepIoPort() {
  useHostTheme();
  const done = TASKS.filter((t) => t.status === "completed").length;

  return (
    <Stack gap={24}>
      <Stack gap={8}>
        <Row gap={8} align="center" wrap>
          <H1>BRep .brep IO port</H1>
          <Pill size="sm" tone="success" active>
            ASCII+Bin G0 PASS
          </Pill>
          <Pill size="sm" tone="success" active>
            TDB shade OK
          </Pill>
          <Pill size="sm" tone="neutral">
            {done}/{TASKS.length} tasks
          </Pill>
        </Row>
        <Text tone="secondary">
          <Code>BRepTools</Code> ASCII + <Code>BinTools</Code> binary Write/Read against{" "}
          <Code>data/modeling</Code> L1/L2. Board: <Code>docs/goals/brep-io-port/</Code>
        </Text>
      </Stack>

      <Grid columns={4} gap={12}>
        <Stat value="PASS" label="G0-RT ascii+bin" tone="success" />
        <Stat value="6/6" label="prim-* models" tone="success" />
        <Stat value="2170" label="TDB mesh faces" tone="success" />
        <Stat value={`${done}/${TASKS.length}`} label="tasks done" />
      </Grid>

      <Callout tone="success" title="Oracle met (2026-11-21; re-verified 2026-11-23)">
        <Code>brep_g0_roundtrip</Code>: G0-RT PASS ascii+bin (6 models). Default{" "}
        <Code>WithTriangles=false</Code>; T011 mesh tables land empty N=0 sections for G0.
        Writer no longer clamps edge ranges to curve domain (matches{" "}
        <Code>BRepTools_ShapeSet.cxx</Code>).
      </Callout>

      <Callout tone="success" title="TDB shade (2026-11-23)">
        Root cause was <Code>UpdateParam3d</Code> treating short open BSplines as closed via{" "}
        <Code>preci</Code> chord length (<Code>GeometricTool.cxx:238</Code> uses{" "}
        <Code>IsClosed()</Code>). Fixed in <Code>step/read_geometry/curves.rs</Code>. OCCT
        whole-shape mesh on regenerated <Code>data/output/occ/TDB.brep</Code>: with=2170.
        Do not reintroduce writer-side range clamp.
      </Callout>

      <H2>G0-RT census (L1 V/E/W/F/Sh/So)</H2>
      <Table
        headers={["model", "Write bytes", "census", "result"]}
        rows={G0_ROWS}
        striped
      />

      <H2>OCCT IncrementalMesh (defl=1, ang=0.5)</H2>
      <Table headers={["source", "mesh", "flags"]} rows={MESH_ROWS} striped />
      <Text tone="tertiary" size="small">
        Source: zz_brep_whole_mesh / zz_tdb_step_mesh · 2026-11-23
      </Text>

      <H2>OCCT LOC map</H2>
      <Table
        headers={["phase", "block", "~LOC", "crate"]}
        rows={LOC_ROWS}
        striped
      />

      <Divider />

      <H2>Tasks</H2>
      <TodoListCard todos={TASKS} />

      <Callout tone="neutral" title="Side notes">
        Bezier/BSpline surface ASCII+binary IO landed. Parked: PolygonOnSurface stream IO.
        A-04/A-05/A-06 green (WithTriangles default, binary V4, precision(17)). Canonical OCCT:{" "}
        <Code>D:\source\OCCT-src</Code> V8_0_1. Audit board:{" "}
        <Code>canvases/occt-port-audit-2026-11-22.canvas.tsx</Code> revision a3.
      </Callout>
    </Stack>
  );
}
