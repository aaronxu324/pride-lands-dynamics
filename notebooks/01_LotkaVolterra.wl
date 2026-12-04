(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 01. Lotka-Volterra, the smallest meaningful model*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*Two species. Herds of zebra and wildebeest (Z, animals per km^2) are hunted by lions (L, lions per km^2). This is the smallest model in which predator and prey can coexist, and it sets the baseline that later notebooks improve on.*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];
Get[FileNameJoin[{$nbDir, "solvers.wl"}]];


(* ::Section:: *)
(*1. Assumptions and dimensional model*)


(* ::Item:: *)
(*Without lions, herds grow exponentially at rate r (no food limit yet).*)


(* ::Item:: *)
(*Lions meet herds at random, so kills occur at rate a Z L (mass action, no satiation).*)


(* ::Item:: *)
(*Each kill converts into new lions with efficiency \[Eta]. Lions die at constant per-capita rate m.*)


(* ::Item:: *)
(*No age structure, space, seasons or other species. Populations are large enough to treat as continuous.*)


dimRHS = {r Z - a Z L, \[Eta] a Z L - m L};   (* {dZ/dt, dL/dt}, with conversion efficiency \[Eta] *)


(* ::Section:: *)
(*2. Nondimensionalisation*)


(* ::Text:: *)
(*Choose the herds' growth time 1/r as the characteristic time, \[Tau] = r t. Scale herds by the density at which lions break even, Z = (m/(\[Eta] a)) z, and lions by the density at which herds stop growing, L = (r/a) l. Applying the chain rule below confirms that the four parameters collapse into one group, \[Alpha] = m/r, the ratio of lion death rate to herd growth rate.*)


scales = {Z -> m/(\[Eta] a) z, L -> r/a l};
ndRHS = Simplify[{(\[Eta] a/m) (1/r) dimRHS[[1]], (a/r) (1/r) dimRHS[[2]]} /. scales]


(* ::Text:: *)
(*Result: dz/d\[Tau] = z(1 - l) and dl/d\[Tau] = \[Alpha] l (z - 1). Characteristic scale: Fryxell et al. (2007) give a maximum growth rate for Serengeti wildebeest of 2.884 \[Times] 10^-4 per day, about 0.105 per year, so one unit of \[Tau] is roughly 9.5 years.*)


rYear = 2.884*^-4*365.25;
{"r per year" -> rYear, "one tau unit in years" -> 1/rYear}


(* ::Section:: *)
(*3. Fixed points and linear stability*)


f = {z (1 - l), alpha l (z - 1)};
fps = Solve[f == {0, 0}, {z, l}]
J = D[f, {{z, l}}];
Table[{fp, Eigenvalues[J /. fp]}, {fp, fps}]


(* ::Text:: *)
(*The origin is a saddle (eigenvalues 1 and -\[Alpha]): herds alone explode and lions alone die out. The coexistence point (1, 1) has purely imaginary eigenvalues \[PlusMinus]i\[Sqrt]\[Alpha]. Linearisation alone cannot decide its stability, but the conserved quantity below shows it is a true centre.*)


(* ::Section:: *)
(*4. Conserved quantity*)


Hs = alpha (z - Log[z]) + (l - Log[l]);
Simplify[D[Hs, z] f[[1]] + D[Hs, l] f[[2]]]


(* ::Text:: *)
(*dH/d\[Tau] = 0, so every orbit is a closed level curve of H. The amplitude of the cycle is fixed forever by the starting state.*)


(* ::Section:: *)
(*5. Phase portrait and time series*)


a1 = 1.;
fN = f /. alpha -> a1; HN = Hs /. alpha -> a1;
lvSol[{z0_, l0_}, a_, T_] := NDSolveValue[{zz'[t] == zz[t] (1 - ll[t]),
    ll'[t] == a ll[t] (zz[t] - 1), zz[0] == z0, ll[0] == l0}, {zz, ll}, {t, 0, T},
   PrecisionGoal -> 10, AccuracyGoal -> 10, MaxSteps -> Infinity];
levels = (HN /. {z -> #, l -> 1}) & /@ {1.25, 1.6, 2.2, 3., 4.};
figPhase = Show[
  StreamPlot[fN, {z, 0, 5}, {l, 0, 4}, StreamStyle -> GrayLevel[0.8], StreamPoints -> Coarse],
  ContourPlot[HN, {z, 0.05, 5}, {l, 0.05, 4}, Contours -> levels, ContourShading -> None,
   ContourStyle -> Directive[cZebra, Thickness[0.004]], PlotPoints -> 60],
  Graphics[{PointSize[0.02], Black, Point[{1, 1}], cAlert, Point[{0, 0}]}],
  FrameLabel -> {"herd density z", "lion density l"}, PlotRange -> {{0, 5}, {0, 4}}]


s1 = lvSol[{2.2, 1}, a1, 30];
figTS = Plot[{s1[[1]][t], s1[[2]][t]}, {t, 0, 30}, PlotStyle -> {cZebra, cLion},
  PlotLegends -> lineKey[{"herds z", "lions l"}], FrameLabel -> {"time \[Tau]", "density"},
  PlotRange -> All]


(* ::Text:: *)
(*Lion peaks lag herd peaks by about a quarter of a cycle, the classic predator-prey signature.*)


(* ::Section:: *)
(*6. Period depends on amplitude*)


period[z0_, a_] := Module[{tt},
   tt = Reap[NDSolve[{zz'[t] == zz[t] (1 - ll[t]), ll'[t] == a ll[t] (zz[t] - 1),
        zz[0] == z0, ll[0] == 1, WhenEvent[ll[t] - 1 == 0 && zz[t] > 1, Sow[t]]},
       {zz, ll}, {t, 0, 200}, PrecisionGoal -> 10, MaxSteps -> Infinity]][[2]];
   If[tt === {}, Missing[], First[Differences[First[tt]]]]];
per = Table[{z0, period[z0, a1]}, {z0, 1.05, 4.5, 0.25}];
"period of the orbit starting at z0 = 4.3" -> period[4.3, a1]
figPeriod = Show[ListPlot[per, PlotStyle -> cZebra, PlotMarkers -> Automatic],
  Plot[2 Pi/Sqrt[a1], {z, 1, 4.6}, PlotStyle -> Directive[Dashed, cGrey]],
  FrameLabel -> {"starting herd density z0 (with l0 = 1)", "cycle period in \[Tau]"},
  PlotRange -> {{1, 4.6}, {6, 8.6}}]


(* ::Text:: *)
(*Small cycles have period 2\[Pi]/\[Sqrt]\[Alpha], about 6.3 units of \[Tau] or 60 years. Larger cycles are slower because the populations spend long stretches near zero.*)


(* ::Section:: *)
(*7. Sensitivity to initial conditions: an ensemble*)


(* ::Text:: *)
(*Forty members start within \[PlusMinus]20% of (1.5, 1). Each one keeps its own orbit forever, and nothing pulls the members back together. Their slightly different periods slowly smear the ensemble mean (black).*)


SeedRandom[1];
ens = Table[lvSol[{1.5 (1 + RandomReal[{-0.2, 0.2}]), 1 + RandomReal[{-0.2, 0.2}]}, a1, 150], {40}];
tg = Range[0, 150, 0.1];
lTr = Table[s[[2]] /@ tg, {s, ens}];
figEns = ListLinePlot[Append[Transpose[{tg, #}] & /@ lTr, Transpose[{tg, Mean[lTr]}]],
  PlotStyle -> Append[ConstantArray[Directive[cLion, Opacity[0.25], Thickness[0.002]], Length[lTr]],
    Directive[Black, Thickness[0.006]]],
  FrameLabel -> {"time \[Tau]", "lion density l"}, PlotRange -> All, ImageSize -> 600]


(* ::Section:: *)
(*8. Cross-check with the hand-written RKF45*)


rk = rkf45[Function[{t, u}, {u[[1]] (1 - u[[2]]), a1 u[[2]] (u[[1]] - 1)}], {2.2, 1.}, {0, 30}, 1.*^-10];
"max |RKF45 - NDSolve| on [0, 30]" -> Max[Norm /@ (rk["u"] - Transpose[{s1[[1]] /@ rk["t"], s1[[2]] /@ rk["t"]}])]


(* ::Section:: *)
(*9. Interactive exploration*)


Manipulate[
 Show[StreamPlot[{z (1 - l), a l (z - 1)}, {z, 0, 5}, {l, 0, 4}, StreamStyle -> GrayLevel[0.8]],
  ParametricPlot[Evaluate[Through[lvSol[{z0, l0}, a, 40][t]]], {t, 0, 40}, PlotStyle -> cZebra],
  PlotRange -> {{0, 5}, {0, 4}}, FrameLabel -> {"z", "l"}],
 {{a, 1., "\[Alpha] = m/r"}, 0.2, 3}, {{z0, 2., "z0"}, 0.1, 4.5}, {{l0, 1., "l0"}, 0.1, 3.5}]


(* ::Section:: *)
(*10. Export and limitations*)


exportFig["fig01_lv_phase", figPhase];
exportFig["fig01_lv_timeseries", figTS];
exportFig["fig01_lv_period", figPeriod];
exportFig["fig01_lv_ensemble", figEns];


(* ::Item:: *)
(*Structurally unstable. Any small change to the equations, such as a little density dependence, destroys the family of closed orbits, so the model's predictions cannot be trusted.*)


(* ::Item:: *)
(*Without lions the herds grow without limit, which no grassland can sustain.*)


(* ::Item:: *)
(*Lions never get full. Kill rate grows without bound with herd size.*)


(* ::Item:: *)
(*These three failures motivate notebook 02, which adds a carrying capacity and lion satiation.*)
