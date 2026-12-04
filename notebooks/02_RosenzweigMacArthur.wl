(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 02. Carrying capacity and satiated lions (Rosenzweig-MacArthur)*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*Notebook 01 failed in three ways: herds grew without limit, lions never got full, and the cycles were structurally unstable. Two new assumptions fix all three. Grass limits the herds (logistic growth with carrying capacity K), and lions need time to kill and digest, so their kill rate saturates (Holling type II functional response).*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];
Get[FileNameJoin[{$nbDir, "solvers.wl"}]];


(* ::Section:: *)
(*1. Dimensional model*)


(* ::Item:: *)
(*Herds: dZ/dt = r Z (1 - Z/K) - a Z L / (1 + a T Z), where T is the handling time per kill (chasing, eating, digesting).*)


(* ::Item:: *)
(*Lions: dL/dt = \[Eta] a Z L / (1 + a T Z) - m L, where \[Eta] converts kills into new lions.*)


(* ::Item:: *)
(*Kill rate per lion rises linearly when herds are scarce and levels off at 1/T when they are plentiful.*)


(* Kcap is the carrying capacity K of the text. K itself is a built-in Wolfram symbol, so it is not used as a variable. *)
dimRHS = {r Z (1 - Z/Kcap) - a Z L/(1 + a T Z), \[Eta] a Z L/(1 + a T Z) - m L};


(* ::Section:: *)
(*2. Nondimensionalisation*)


(* ::Text:: *)
(*Time is again scaled by the herds' growth rate, \[Tau] = r t. Herds are measured against the density at which a lion's kill rate is half its maximum, z = a T Z, and lions as l = a L / r. Seven parameters collapse to three groups.*)


(* ::Item:: *)
(*k = a T K is the enrichment of the land, its carrying capacity in units of the lions' half-saturation density.*)


(* ::Item:: *)
(*b = \[Eta]/(T r) is the lions' maximum birth rate relative to herd growth.*)


(* ::Item:: *)
(*d = m/r is the lion death rate relative to herd growth.*)


nd = Simplify[{(a T/r) dimRHS[[1]], (a/r^2) dimRHS[[2]]} /.
   {Z -> z/(a T), L -> r l/a, Kcap -> k/(a T), \[Eta] -> b T r, m -> d r}]


(* ::Text:: *)
(*This simplifies to dz/d\[Tau] = z(1 - z/k) - z l/(1 + z) and dl/d\[Tau] = l (b z/(1 + z) - d).*)


(* ::Subsection:: *)
(*Where the Serengeti sits*)


(* ::Text:: *)
(*Fryxell et al. (2007) measured the lion-wildebeest interaction directly. Search area a = 1.16 km^2 per day, handling time 0.045 days plus a digestion pause of 1.422 days per wildebeest, K = 49.6 wildebeest per km^2, and a mean pride size G = 6.3. Lions in a pride share each kill, which divides the effective attack rate by G and adds each member's handling time.*)


kSolitary = 1.16 (0.045 + 1.422) 49.6;
kPride = (1.16/6.3) (6.3*0.045 + 1.422) 49.6;
{"k, solitary lions" -> kSolitary, "k, lions in prides" -> kPride}


(* ::Section:: *)
(*3. Fixed points, transcritical and Hopf bifurcations*)


f = {z (1 - z/k) - z l/(1 + z), l (b z/(1 + z) - d)};
fps = Solve[f == {0, 0}, {z, l}]
J = D[f, {{z, l}}];
coex = {z -> d/(b - d), l -> (1 + d/(b - d)) (1 - d/((b - d) k))};
{"trace" -> Simplify[Tr[J /. coex]], "determinant" -> Simplify[Det[J /. coex]]}


Solve[Simplify[Tr[J /. coex]] == 0 && b > d > 0 && k > 0, k]


(* ::Text:: *)
(*Three equilibria exist. (0, 0) is a saddle. At (k, 0) the herds sit at carrying capacity with no lions. The coexistence point is z* = d/(b - d), l* = (1 + z* )(1 - z*/k).*)


(* ::Item:: *)
(*Transcritical bifurcation at k = z*. Below it the land cannot feed lions, and (k, 0) is stable. Above it lions can invade, and the coexistence point takes over its stability.*)


(* ::Item:: *)
(*Hopf bifurcation at k_H = (b + d)/(b - d). The determinant is positive whenever lions exist, so stability is set by the sign of the trace. It changes sign exactly when the hump of the herd nullcline passes the lion nullcline. Enriching the land beyond k_H destabilises the community. This is Rosenzweig's (1971) paradox of enrichment.*)


bN = 0.7; dN = 0.6;
zStar = dN/(bN - dN); kH = (bN + dN)/(bN - dN);
{"z* (lions can invade when k exceeds this)" -> zStar, "Hopf point kH" -> kH}


(* ::Text:: *)
(*The scaling can be reversed with the pride-level search rate and handling time of section 2. This gives real densities for the coexistence point, and the range of pride sizes G for which lions and herds coexist stably (z* < k < kH).*)


aPride = 1.16/6.3; tPride = 6.3*0.045 + 1.422;   (* km^2 searched per day, days per wildebeest *)
zUnit = 1/(aPride tPride);   (* wildebeest per km^2 in one unit of z *)
lUnit = 2.884*^-4/aPride;    (* lions per km^2 in one unit of l, r/a *)
{"wildebeest per km^2 in one unit of z" -> zUnit, "z* in wildebeest per km^2" -> zStar zUnit,
 "z* as a fraction of K = 49.6 per km^2" -> zStar zUnit/49.6,
 "lions per km^2 in one unit of l" -> lUnit, "l* at k = 10 in lions per km^2" -> lUnit (1 + zStar) (1 - zStar/10)}


kOfG[g_] := (1.16/g) (g*0.045 + 1.422) 49.6;   (* enrichment for a pride of g lions sharing each kill *)
{"k for prides of 6.3" -> kOfG[6.3],
 "smallest pride with stable coexistence (k = kH)" -> (gg /. First@NSolve[kOfG[gg] == kH, gg]),
 "largest pride with stable coexistence (k = z*)" -> (gg /. First@NSolve[kOfG[gg] == zStar, gg])}


evTable = Table[{k0, Eigenvalues[J /. coex /. {b -> bN, d -> dN, k -> k0}]}, {k0, {10., 13., 16.}}];
Grid[Prepend[evTable, {"k", "eigenvalues at coexistence"}], Frame -> All]


omegaH = Abs[Im[First[Eigenvalues[J /. coex /. {b -> bN, d -> dN, k -> kH}]]]];
rYear = 2.884*^-4*365.25;
{"period at the Hopf point (tau)" -> 2 Pi/omegaH, "in years" -> 2 Pi/omegaH/rYear,
 "e-folding time of disturbances at k = 10 (years)" -> 1/Abs[Re[evTable[[1, 2, 1]]]]/rYear}


(* ::Section:: *)
(*4. Three regimes in the phase plane*)


rhs[k_][{z_, l_}] := {z (1 - z/k) - z l/(1 + z), l (bN z/(1 + z) - dN)};
sim[k_, u0_, T_] := NDSolveValue[{zz'[t] == rhs[k][{zz[t], ll[t]}][[1]],
    ll'[t] == rhs[k][{zz[t], ll[t]}][[2]], zz[0] == u0[[1]], ll[0] == u0[[2]]},
   {zz, ll}, {t, 0, T}, PrecisionGoal -> 10, AccuracyGoal -> 10, MaxSteps -> Infinity];
regime[k_, title_] := Module[{s = sim[k, {0.6 k, 1.5}, 400]},
   Show[StreamPlot[rhs[k][{z, l}], {z, 0, 1.1 k}, {l, 0, 6}, StreamStyle -> GrayLevel[0.8],
     StreamPoints -> Coarse],
    ContourPlot[{z (1 - z/k) - z l/(1 + z) == 0, bN z/(1 + z) - dN == 0}, {z, 0.01, 1.1 k},
     {l, 0, 6}, ContourStyle -> {Directive[cZebra, Thick], Directive[cLion, Thick]}],
    ParametricPlot[{s[[1]][t], s[[2]][t]}, {t, 0, 400}, PlotStyle -> Black, PlotPoints -> 500],
    PlotLabel -> title, FrameLabel -> {"herd density z", "lion density l"},
    PlotRange -> {{0, 1.1 k}, {0, 6}}, ImageSize -> 320]];
figRegimes = GraphicsRow[{regime[4., "k = 4, lions die out"],
   regime[10., "k = 10, stable coexistence"], regime[16., "k = 16, limit cycle"]},
  ImageSize -> 1000, Spacings -> 10]


(* ::Text:: *)
(*Grey streamlines show the flow. Blue is the herd nullcline (the hump) and orange the lion nullcline (vertical line z = z* ). Black is one trajectory.*)


(* ::Section:: *)
(*5. Bifurcation diagram: the paradox of enrichment*)


lStar[k_] := (1 + zStar) (1 - zStar/k);
(* close to kH the cycle settles slowly, so those runs are integrated for longer *)
kCycle = Join[{13.02, 13.05}, Range[13.1, 14, 0.1], Range[14.25, 30, 0.25]];
cyc = Table[With[{tEnd = If[k < 13.5, 20000, 4000]},
    With[{s = sim[k, {k/2, 1.}, tEnd]},
     With[{zs = s[[1]] /@ Range[tEnd - 600, tEnd, 0.05], ls = s[[2]] /@ Range[tEnd - 600, tEnd, 0.05]},
      {k, Min[zs], Max[zs], Min[ls], Max[ls]}]]], {k, kCycle}];
(* the cycle is born at the Hopf point with zero size *)
cyc = Prepend[cyc, {kH, zStar, zStar, lStar[kH], lStar[kH]}];


figBifHerds = Show[
  Plot[k, {k, 0, zStar}, PlotStyle -> Directive[cZebra, Thick]],
  Plot[k, {k, zStar, 30}, PlotStyle -> Directive[cZebra, Dashed]],
  Plot[zStar, {k, zStar, kH}, PlotStyle -> Directive[cZebra, Thick]],
  Plot[zStar, {k, kH, 30}, PlotStyle -> Directive[cZebra, Dashed]],
  ListLinePlot[{cyc[[All, {1, 2}]], cyc[[All, {1, 3}]]}, PlotStyle -> Directive[cZebra, Thick]],
  Graphics[{cGrey, Dashed, Line[{{kPride, 0}, {kPride, 30}}],
    Text[note["Serengeti prides", cGrey], {kPride + 0.3, 27}, {-1, 0}],
    Black, Text[note["transcritical"], {zStar, 1.5}, {-1, 0}],
    Text[note["Hopf"], {kH - 0.4, zStar - 1.2}, {1, 0}]}],
  FrameLabel -> {"enrichment k", "herd density z"}, PlotRange -> {{0, 30}, {0, 30}}]


figBifLions = Show[
  Plot[0, {k, 0, zStar}, PlotStyle -> Directive[cLion, Thick]],
  Plot[0, {k, zStar, 30}, PlotStyle -> Directive[cLion, Dashed]],
  Plot[lStar[k], {k, zStar, kH}, PlotStyle -> Directive[cLion, Thick]],
  Plot[lStar[k], {k, kH, 30}, PlotStyle -> Directive[cLion, Dashed]],
  ListLinePlot[{cyc[[All, {1, 4}]], cyc[[All, {1, 5}]]}, PlotStyle -> Directive[cLion, Thick]],
  Graphics[{cGrey, Dashed, Line[{{kPride, 0}, {kPride, 12}}]}],
  FrameLabel -> {"enrichment k", "lion density l"}, PlotRange -> {{0, 30}, {0, 12}}]


figMinHerd = ListLogPlot[cyc[[All, {1, 2}]], Joined -> True, PlotStyle -> Directive[cZebra, Thick],
  FrameLabel -> {"enrichment k", "lowest herd density on the cycle"}, PlotRange -> All]
"lowest herd density on the cycle at k = 30" -> cyc[[-1, 2]]


(* ::Text:: *)
(*Solid lines are stable states, dashed unstable, and the thick curves the maximum and minimum of the limit cycle. The cycle is born at the Hopf point with zero size and widens like the square root of k - k_H, so it grows quickly once k passes k_H. At k = 30 the herds' low point is a few millionths of the half-saturation density, so a real population would be wiped out by chance long before the cycle returned. Richer grazing makes the system more fragile, not less.*)


(* ::Section:: *)
(*6. Sensitivity to parameters: an ensemble near the Hopf point*)


(* ::Text:: *)
(*At k = 12 the nominal system sits just inside the stable regime. Each of k, b and d is perturbed independently by up to \[PlusMinus]10%. Every member is classified exactly from the conditions of section 3. Lions die out if b \[LessEqual] d or z* \[GreaterEqual] k, the populations cycle if k > kH, and otherwise they settle to steady coexistence.*)


SeedRandom[2];
ensPar = Table[{1 + RandomReal[{-0.1, 0.1}], 1 + RandomReal[{-0.1, 0.1}],
    1 + RandomReal[{-0.1, 0.1}]}, {150}];
analytic[{fk_, fb_, fd_}] := With[{k = 12 fk, b = bN fb, d = dN fd},
   Which[b <= d || d/(b - d) >= k, "lions die out", k > (b + d)/(b - d), "boom-bust cycles",
    True, "steady coexistence"]];
outcomes = analytic /@ ensPar;
counts = Counts[outcomes]


(* ::Text:: *)
(*Classifying the members by simulation instead is a useful check, but it needs care. Close to a bifurcation a disturbance decays very slowly, so a member still spiralling in after 3000 time units looks like a cycle. The cell below counts the members that a 3000-unit simulation gets wrong.*)


classify[{fk_, fb_, fd_}] := Module[{k = 12 fk, b = bN fb, d = dN fd, s, ls},
   s = NDSolveValue[{zz'[t] == zz[t] (1 - zz[t]/k) - zz[t] ll[t]/(1 + zz[t]),
      ll'[t] == ll[t] (b zz[t]/(1 + zz[t]) - d), zz[0] == 6., ll[0] == 2.},
     {zz, ll}, {t, 0, 3000}, MaxSteps -> Infinity];
   ls = s[[2]] /@ Range[2500, 3000, 0.5];
   Which[Max[ls] < 10^-3, "lions die out", Max[ls] - Min[ls] < 10^-3,
    "steady coexistence", True, "boom-bust cycles"]];
simOutcomes = classify /@ ensPar;
{"counts from simulation" -> Counts[simOutcomes],
 "members misclassified by simulation" -> Count[Transpose[{outcomes, simOutcomes}], {o_, s_} /; o =!= s]}


figEnsPar = BarChart[Lookup[counts, {"lions die out", "steady coexistence", "boom-bust cycles"}, 0],
  ChartLabels -> {"lions die out", "steady", "cycles"}, ChartStyle -> {cAlert, cZebra, cLion},
  Frame -> True, FrameLabel -> {None, "ensemble members (of 150)"},
  BaseStyle -> {FontFamily -> "Arial", FontSize -> 16}, ImageSize -> 380]


bmd = (bN ensPar[[All, 2]] - dN ensPar[[All, 3]]);
figEnsScatter = ListPlot[
  Table[Pick[Transpose[{12 ensPar[[All, 1]], bmd}], outcomes, o], {o, {"lions die out", "steady coexistence", "boom-bust cycles"}}],
  PlotStyle -> {cAlert, cZebra, cLion}, PlotMarkers -> {Automatic, 7},
  PlotLegends -> pointKey[{"lions die out", "steady", "cycles"}],
  FrameLabel -> {"enrichment k", "lion surplus b - d"}]


(* ::Text:: *)
(*The outcome is decided almost entirely by b - d, the lions' margin between maximum births and deaths. With b - d = 0.1 nominally, a \[PlusMinus]10% error in either rate can flip the prediction from extinction to steady state to boom and bust. Measuring lion demography matters more than measuring the grass.*)


(* ::Section:: *)
(*7. Initial conditions do not matter once a limit cycle exists*)


SeedRandom[3];
ics = Table[{RandomReal[{0.5, 15}], RandomReal[{0.2, 5}]}, {30}];
sols = sim[16., #, 300] & /@ ics;
figICs = Show[
  ParametricPlot[Evaluate[Table[{s[[1]][t], s[[2]][t]}, {s, sols}]], {t, 0, 150},
   PlotStyle -> Directive[GrayLevel[0.6], Opacity[0.4], Thickness[0.002]], PlotPoints -> 300],
  ParametricPlot[{sols[[1, 1]][t], sols[[1, 2]][t]}, {t, 250, 300},
   PlotStyle -> Directive[cLion, Thickness[0.008]]],
  FrameLabel -> {"herd density z", "lion density l"}, PlotRange -> {{0, 17}, {0, 6}}]


(* ::Text:: *)
(*Thirty random starts at k = 16 all converge onto the same cycle (orange). The limit cycle is a robust attractor, unlike the neutral cycles of notebook 01. Two-dimensional models can do no more than this. By the Poincar\:00e9-Bendixson theorem, chaos needs at least three dimensions, which notebook 03 adds.*)


(* ::Section:: *)
(*8. Cross-check with the hand-written RKF45*)


rk = rkf45[Function[{t, u}, rhs[16.][u]], {9.6, 1.5}, {0, 200}, 1.*^-10];
sRef = sim[16., {9.6, 1.5}, 200];
"max |RKF45 - NDSolve| on [0, 200]" -> Max[Norm /@ (rk["u"] - Transpose[{sRef[[1]] /@ rk["t"], sRef[[2]] /@ rk["t"]}])]


(* ::Section:: *)
(*9. Interactive exploration*)


Manipulate[
 Module[{s = NDSolveValue[{zz'[t] == zz[t] (1 - zz[t]/k) - zz[t] ll[t]/(1 + zz[t]),
     ll'[t] == ll[t] (b zz[t]/(1 + zz[t]) - d), zz[0] == 0.6 k, ll[0] == 1.5}, {zz, ll}, {t, 0, 300}]},
  Show[StreamPlot[{z (1 - z/k) - z l/(1 + z), l (b z/(1 + z) - d)}, {z, 0, 1.1 k}, {l, 0, 8},
    StreamStyle -> GrayLevel[0.85]],
   ParametricPlot[{s[[1]][t], s[[2]][t]}, {t, 0, 300}, PlotStyle -> Black],
   PlotRange -> {{0, 1.1 k}, {0, 8}}, FrameLabel -> {"z", "l"}]],
 {{k, 10., "enrichment k"}, 2, 30}, {{b, 0.7, "b"}, 0.3, 2}, {{d, 0.6, "d"}, 0.1, 1.5}]


(* ::Section:: *)
(*10. Export and limitations*)


exportFig["fig02_rm_regimes", figRegimes];
exportFig["fig02_rm_bif_herds", figBifHerds];
exportFig["fig02_rm_bif_lions", figBifLions];
exportFig["fig02_rm_minherd", figMinHerd];
exportFig["fig02_rm_ensemble", figEnsPar];
exportFig["fig02_rm_ensemble_scatter", figEnsScatter];
exportFig["fig02_rm_ics", figICs];


(* ::Item:: *)
(*Grass is only a fixed carrying capacity, not a population that herds can deplete.*)


(* ::Item:: *)
(*No competitors, poachers or seasons, so nothing yet threatens the system from outside.*)


(* ::Item:: *)
(*Two dimensions cannot produce chaos. Notebook 03 adds grass as a third trophic level, and notebook 04 adds Scar's hyenas.*)
