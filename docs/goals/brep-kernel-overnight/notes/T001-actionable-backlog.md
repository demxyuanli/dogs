# T001 Scout — actionable BRep residual backlog (re-Scout 2026-11-21)

## Actionable (cxx live branch + G0-G5 regress)

| Rank | Gap | Files | Verify |
|---|---|---|---|
| — | *(empty)* | — | — |

## Parked (not actionable / no proven G0-G5 miss)

- OCCT_DEBUG / Message_Msg / SendWarning / progress scopes
- `shell_offset` general path via `PerformByJoin` (P019); convex/sphere fast paths for G4
- brep_fill without MODELS row
- processUNK (compiled out)
- `FDSSDM_prepare` (no live `FDSSDM_sordor` reader)
- `FaceInterferenceTool.isLine` forced false in OCCT
- `FBOX_Prepare` process-wide HBoxTool
- `CheckFaceClosed2d` / `CorrectTolerances` (dead / missing BRepCheck_Wire::Orientation)
- `FUN_onboundsper` failed-projection out-param (OCCT reads uninit)
- FIR `FUN_tool_projPonC` after `pardef=false` (never reached)
- `FUN_ds_unkeepEVIonGb1` / `FUN_ds_FEIGb1TO0` (commented-out callers)
- LineInter `WPoint` Restriction arm unreachable via OCCT `NbWPoint` (Walking-only)
- commented-out OCCT blocks (`FUN_correctDegeneratedE`, etc.)
- SameRange HashMap vs `BRep_Builder` UpdateCurves insertion order (`brep_lib_same_range.rs` / `BRep_Builder.cxx:58-95`) — agrees when ranges consistent; no inconsistent-range gate miss
- `GeomTrimmedCurve` `Curve::is_closed` (`Geom_TrimmedCurve.cxx:155-168`) — Project path uses UIso/VIso, not Trimmed dyn
- `SurfaceOfLinearExtrusion::IsUClosed` still periodic proxy (`cxx:325-328`) — Extrusion.step present but open-basis delta unproven vs IsPeriodic
- Cos `ValidateEdge` TolU `CurveOnSurface::Resolution` deferral (`Adaptor3d_CurveOnSurface.cxx:1364-1370`)
- Approx_BSplineApprox quality inside CheckPCurve reproject — measured inert on STEP v/f (`CHECK_PCURVE_REPROJECT` already true)

## Closed (overnight + post soft-wall)

- P001–P019: FC2D / CurveTool / FuseEdges / CORRISO / GMerge / PerformByJoin / …
- P020 `SsrComposer` PrepareUnits on SR/SRR (Inventor T0M/acs10)
- P021 `actor_read::transfer_srr` `aNbRep` (`cxx:2704`)
- P022 `T312_WIRE_XSALGO_CHECKPCURVE=true` (`TranslateEdgeLoop.cxx:175`)
- P023 Project range-widen via `Curve::is_closed` + BSpline Computational
