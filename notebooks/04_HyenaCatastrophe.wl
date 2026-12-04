(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 04. Scar's hyenas: catastrophe, hysteresis and Simba's return*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*In the film, Scar lets the hyenas of the Shadow Lands into the Pride Lands, the herds vanish, and the land stays barren until Simba returns. Here hyenas are added to the herd-lion model of notebook 02 as an outside threat. Hyena numbers are set by Scar, not by the herds, so hyena pressure h enters as a control parameter. The aim is to find the thresholds that trigger collapse, explain why reversing them does not bring the herds back, and test which interventions would.*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];
Get[FileNameJoin[{$nbDir, "solvers.wl"}]];


(* ::Section:: *)
(*1. Assumptions and model*)


(* ::Item:: *)
(*Spotted hyenas are generalists. When herds are scarce they scavenge or switch prey, and they hunt herds heavily only once herds are common (P\:00e9riquet et al. 2015). This prey switching gives a sigmoidal, type III kill rate per hyena, c Z^2/(Z0^2 + Z^2).*)


(* ::Item:: *)
(*Hyena density N is fixed by Scar, so the herds lose N c Z^2/(Z0^2 + Z^2). Scaling as in notebook 02 gives h = a T c N / r (hyena pressure) and e = a T Z0 (the herd density at which hyenas switch on).*)


(* ::Item:: *)
(*Lions follow notebook 02. Lions below a quasi-extinction density of 0.01 are treated as gone, because a handful of animals cannot rebuild a population. Recovery then needs reintroduction (Simba's return).*)


kN = 10.; bN = 0.7; dN = 0.6; eN = 1.;
rYear = 2.884*^-4*365.25;   (* herd growth rate per year, so one unit of tau is 1/rYear years *)
rhs4[h_][{z_, l_}] := {z (1 - z/kN) - z l/(1 + z) - h z^2/(eN^2 + z^2), l (bN z/(1 + z) - dN)};
J4[h_][{z0_, l0_}] := Module[{zz, ll}, D[rhs4[h][{zz, ll}], {{zz, ll}}] /. {zz -> z0, ll -> l0}];
zStar = dN/(bN - dN);
lStar[h_] := (1 + zStar) (1 - zStar/kN - h zStar/(eN^2 + zStar^2));


(* ::Section:: *)
(*2. Equilibria: lions buffer the herds, then vanish*)


(* ::Text:: *)
(*With lions present, the lion nullcline pins herds at z* = d/(b - d) whatever the hyena pressure. Lions absorb the extra pressure instead, so l* falls linearly with h. Herd counts give no warning while lions are disappearing. Lions are lost in a transcritical bifurcation when l* reaches zero.*)


Hfun[z_, k_, e_] := (1 - z/k) (e^2 + z^2)/z;   (* h_eq(z): lion-free equilibria satisfy h_eq(z) = h *)
hL = Hfun[zStar, kN, eN];
"hyena pressure at which lions are lost, hL" -> hL


(* ::Section:: *)
(*3. Without lions: the hyena trap (fold bifurcations)*)


(* ::Text:: *)
(*Once the lions are gone, herds obey z' = z(1 - z/k) - h z^2/(e^2 + z^2), the insect-outbreak equation from week 5 (Ludwig et al. 1978). Equilibria satisfy h_eq(z) = (1 - z/k)(e^2 + z^2)/z = h. Branches where h_eq falls with z are stable and branches where it rises are unstable. The folds sit where h_eq'(z) = 0, which reduces to the cubic 2z^3 - k z^2 + e^2 k = 0.*)


folds[k_, e_] := Module[{rts = Select[z /. NSolve[2 z^3 - k z^2 + e^2 k == 0, z, Reals], 0 < # < k &]},
   If[Length[rts] == 2, {Hfun[Min[rts], k, e], Hfun[Max[rts], k, e], Min[rts], Max[rts]},
    {Missing[], Missing[], Missing[], Missing[]}]];
{hDown, hUp, z1, z2} = folds[kN, eN];
{"herds collapse when h exceeds hUp" -> hUp, "collapsed herds recover only when h falls below hDown" -> hDown}


figS = Show[
  ParametricPlot[{Hfun[z, kN, eN], z}, {z, 0.25, z1}, PlotStyle -> Directive[cZebra, Thick]],
  ParametricPlot[{Hfun[z, kN, eN], z}, {z, z1, z2}, PlotStyle -> Directive[cZebra, Dashed]],
  ParametricPlot[{Hfun[z, kN, eN], z}, {z, z2, kN}, PlotStyle -> Directive[cZebra, Thick]],
  Plot[zStar, {h, 0, hL}, PlotStyle -> Directive[cLion, Thickness[0.008]]],
  Graphics[{Dashed, cGrey, Line[{{hDown, 0}, {hDown, 10.5}}], Line[{{hUp, 0}, {hUp, 10.5}}],
    Black, Text[note["hDown"], {hDown, 10.2}, {1.1, 0}], Text[note["hUp"], {hUp, 10.2}, {-1.1, 0}],
    cLion, Text[note["with lions, z = z*", cLion], {0.1, zStar + 0.4}, {-1, 0}]}],
  PlotRange -> {{0, 3.5}, {0, 10.5}}, AspectRatio -> 0.75,
  FrameLabel -> {"hyena pressure h", "herd density z"}]


cuspK[z_] := 2 z^3/(z^2 - 1); cuspH[z_] := (1 + z^2)^2/(2 z^3);
figCusp = Show[
  ParametricPlot[{cuspH[z], cuspK[z]}, {z, 1.01, 12}, PlotStyle -> Directive[Black, Thick], PlotPoints -> 200],
  Graphics[{cAlert, PointSize[0.02], Point[{8/(3 Sqrt[3]), 3 Sqrt[3]}], Dashed, cGrey, Line[{{1, kN}, {4, kN}}],
    Black, Text[note["bistable"], {2.15, 18}], Text[note["cusp", cAlert], {8/(3 Sqrt[3]), 3 Sqrt[3] - 1.5}],
    Text[note["k = 10", cGrey], {3.7, kN + 0.8}]}],
  PlotRange -> {{1, 4}, {0, 30}}, AspectRatio -> 0.75, FrameLabel -> {"hyena pressure h", "enrichment k"}]


(* ::Text:: *)
(*For e = 1 the two fold curves meet in a cusp at k = 3\[Sqrt]3 \[TildeTilde] 5.2, h = 8/(3\[Sqrt]3) \[TildeTilde] 1.54. Below the cusp, herds respond smoothly to hyenas. Above it there is a band of h with two stable states, a healthy one and a barren one. The Pride Lands (k = 10) sit well inside the catastrophe region.*)


(* ::Section:: *)
(*4. Hysteresis in the full model*)


(* ::Text:: *)
(*Hyena pressure is raised in small steps (Scar's reign) and then lowered (Simba's return), with each run starting from where the last one ended. This is the week 5 exercise of changing a parameter mid-simulation.*)


step4[h_, u0_, T_] := Module[{s = NDSolveValue[{zz'[t] == rhs4[h][{zz[t], ll[t]}][[1]],
       ll'[t] == rhs4[h][{zz[t], ll[t]}][[2]], zz[0] == u0[[1]], ll[0] == u0[[2]]},
      {zz, ll}, {t, 0, T}, MaxSteps -> Infinity]},
   {s[[1]][T], If[s[[2]][T] < 10^-4, 0., s[[2]][T]]}];
sweep[hs_, u0_] := FoldList[step4[#2, #1, 800] &, u0, hs];
hGrid = Range[0, 3, 0.025];
fw = Rest@sweep[hGrid, {zStar, lStar[0]}];
bw = Rest@sweep[Reverse[hGrid], fw[[-1]]];
jumpUp = hGrid[[First@FirstPosition[fw[[All, 1]], _?(# < 1 &)]]];
jumpDown = Reverse[hGrid][[First@FirstPosition[bw[[All, 1]], _?(# > 3 &)]]];
{"collapse observed at h" -> jumpUp, "recovery observed at h" -> jumpDown}


figHyst = Show[
  ParametricPlot[{Hfun[z, kN, eN], z}, {z, 0.25, kN}, PlotStyle -> Directive[GrayLevel[0.85], Thickness[0.012]]],
  ListLinePlot[{Transpose[{hGrid, fw[[All, 1]]}], Transpose[{Reverse[hGrid], bw[[All, 1]]}]},
   PlotStyle -> {Directive[cAlert, Thick], Directive[cZebra, Thick]},
   PlotLegends -> lineKey[{"raising h (Scar's reign)", "lowering h (Simba's return)"}, {Right, Top}]],
  ListLinePlot[Transpose[{hGrid, fw[[All, 2]]}], PlotStyle -> Directive[cLion, Dashed]],
  Graphics[{cAlert, Arrowheads[0.04], Arrow[{{jumpUp, 4.8}, {jumpUp, 0.9}}],
    cZebra, Arrow[{{jumpDown, 0.9}, {jumpDown, 7.5}}]}],
  PlotRange -> {{0, 3.2}, {0, 10.5}}, AspectRatio -> 0.75,
  FrameLabel -> {"hyena pressure h", "herd density z (lions dashed)"}]


(* ::Text:: *)
(*The two paths differ. Raising h past hUp crashes the herds, but lowering h back past hUp does nothing. The herds stay barren until h falls below hDown, and the lions do not come back at all. Undoing the cause does not undo the effect.*)


(* ::Section:: *)
(*5. Basins of attraction at h = 2.2*)


hB = 2.2;
zRoots = Sort[z /. NSolve[Hfun[z, kN, eN] == hB && 0 < z < kN, z, Reals]];
saddle = {zRoots[[2]], 0.}; barren = {zRoots[[1]], 0.}; healthy22 = {zStar, lStar[hB]};
{vals, vecs} = Eigensystem[J4[hB][saddle]];
vs = vecs[[First@Ordering[vals, 1]]]; If[vs[[2]] < 0, vs = -vs];
sep = NDSolveValue[{zz'[t] == -rhs4[hB][{zz[t], ll[t]}][[1]], ll'[t] == -rhs4[hB][{zz[t], ll[t]}][[2]],
    zz[0] == saddle[[1]] + 10^-6 vs[[1]], ll[0] == 10^-6 vs[[2]],
    WhenEvent[zz[t] > 10 || ll[t] > 3 || zz[t] < 0, "StopIntegration"]}, {zz, ll}, {t, 0, 200}];
finalZ[{z0_, l0_}] := NDSolveValue[{zz'[t] == rhs4[hB][{zz[t], ll[t]}][[1]],
    ll'[t] == rhs4[hB][{zz[t], ll[t]}][[2]], zz[0] == z0, ll[0] == l0}, zz[300], {t, 0, 300}];
basin = Table[{z0, l0, If[finalZ[{z0, l0}] > 3, 1, 0]}, {l0, 0., 3., 0.1}, {z0, 0.1, 10, 0.2}];
{"saddle (restocking target)" -> saddle, "barren state" -> barren, "healthy state" -> healthy22,
 "largest safe lion density on the separatrix" -> Max[sep[[2]] /@ Range[0, sep[[2]]["Domain"][[1, 2]], 0.1]]}


figBasin = Show[
  ListDensityPlot[Flatten[basin, 1], InterpolationOrder -> 0,
   ColorFunction -> (Blend[{Lighter[cAlert, 0.7], Lighter[cZebra, 0.7]}, #] &), ColorFunctionScaling -> False,
   PlotRange -> {{0, 10}, {0, 3}}],
  ParametricPlot[{sep[[1]][t], sep[[2]][t]}, {t, 0, sep[[1]]["Domain"][[1, 2]]}, PlotStyle -> Directive[Black, Thick]],
  Graphics[{PointSize[0.025], cZebra, Point[healthy22], cAlert, Point[barren], Black, Point[saddle],
    Text[note["recovers"], {7.5, 0.25}], Text[note["collapses"], {5, 2}]}],
  FrameLabel -> {"herd density z", "lion density l"}, AspectRatio -> 0.75]


(* ::Text:: *)
(*Blue starting states recover to the healthy state and orange ones collapse. The black curve is the stable manifold of the saddle, which separates the two. This gives two predictions. Restocking works only if it lifts herds above the saddle density. Reintroducing too many lions at once also tips the system into collapse, because a large pride drives the herds down into the hyena trap.*)


(* ::Section:: *)
(*6. Scenarios: Scar's reign and Simba's return*)


(* ::Text:: *)
(*Every scenario starts in the healthy state with h = 1. Scar raises h to 2.9 between \[Tau] = 20 and 40 and holds it there until \[Tau] = 60. Then Simba returns with one of five strategies.*)


hProfile[t_, hEnd_] := Piecewise[{{1., t < 20}, {1. + 1.9 (t - 20)/20, t < 40}, {2.9, t < 60}}, hEnd];
scenario[hEnd_, tLions_, dLions_, zStock_] := NDSolveValue[{
    zz'[t] == zz[t] (1 - zz[t]/kN) - zz[t] ll[t]/(1 + zz[t]) - hProfile[t, hEnd] zz[t]^2/(eN^2 + zz[t]^2),
    ll'[t] == ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[1.],
    WhenEvent[ll[t] < 0.01, ll[t] -> 0], WhenEvent[t == tLions, ll[t] -> ll[t] + dLions],
    WhenEvent[t == 60, zz[t] -> Max[zz[t], zStock]]}, {zz, ll}, {t, 0, 250}, MaxSteps -> Infinity];
scen = <|
   "A. hyenas cut to h = 2.2" -> scenario[2.2, 1000, 0, 0],
   "B. hyenas cut to h = 1.5" -> scenario[1.5, 1000, 0, 0],
   "C. as B, lions back at \[Tau] = 120" -> scenario[1.5, 120, 0.3, 0],
   "D. h = 2.2, herds restocked, lions back" -> scenario[2.2, 120, 0.3, 4.],
   "E. as D, but a large pride at once" -> scenario[2.2, 120, 1.5, 4.]|>;
endStates = Map[{#[[1]][250], #[[2]][250]} &, scen]


(* Scar's rise is the same in every scenario, so scenario A shows when each population is lost *)
sA = scen["A. hyenas cut to h = 2.2"];
tHerds = SelectFirst[Range[20, 60, 0.01], sA[[1]][#] < 3 &];
tLions = SelectFirst[Range[20, 120, 0.01], sA[[2]][#] == 0 &];
{"herds fall below z = 3 at tau" -> tHerds, "hyena pressure at that moment" -> hProfile[tHerds, 2.2],
 "lions lost at tau" -> tLions, "years from the start of Scar's rise to the herd collapse" -> (tHerds - 20)/rYear}


panel[name_] := Module[{s = scen[name]},
   Show[Plot[{s[[1]][t], s[[2]][t]}, {t, 0, 250}, PlotStyle -> {Directive[cZebra, Thick], Directive[cLion, Thick]},
     PlotRange -> {0, 9}, PlotPoints -> 400],
    Graphics[{Opacity[0.12], cHyena, Rectangle[{20, 0}, {60, 9}]}],
    PlotLabel -> note[name], FrameLabel -> {"time \[Tau]", "density"}, ImageSize -> 330]];
(* the key fills the empty sixth slot of the grid *)
figScen = Grid[Partition[Append[panel /@ Keys[scen],
     LineLegend[{Directive[cZebra, Thick], Directive[cLion, Thick]}, {"herds z", "lions l"}]], 2],
   Spacings -> {1, 1}]


recoveryTime = First[Select[Range[60, 250, 0.05], scen["B. hyenas cut to h = 1.5"][[1]][#] > 5 &]] - 60;
{"herd recovery time in B (tau)" -> recoveryTime, "in years" -> recoveryTime/rYear}


(* ::Text:: *)
(*Cutting the hyenas back to 2.2 (A) achieves nothing. Removing more of them (B) brings the herds back, but the lions never return. Removing hyenas and reintroducing lions (C) brings back both, though with fewer lions than before Scar (1.1 against 1.7), because hyena pressure stays at 1.5 instead of 1. Restocking herds above the saddle (D) achieves recovery without removing as many hyenas, but releasing a large pride at once (E) sends the herds straight back into collapse.*)


(* ::Text:: *)
(*Note the timing of Scar's reign. The herds collapse at h \[TildeTilde] 1.95, long before h reaches hUp = 2.60, and while lions are still present. Section 7 explains why.*)


(* ::Section:: *)
(*7. How fast Scar acts: rate-induced tipping*)


(* ::Text:: *)
(*The thresholds hL and hUp belong to equilibria, so they hold only if h changes slowly enough for the populations to keep up. Lions are slow. Their maximum surplus of births over deaths, b - d = 0.1, means a lion population can grow by at most 10% per unit of \[Tau], about 1% a year. Here Scar's rise from section 6 is stopped at a range of levels and then held for 400 units of \[Tau], at three speeds. A fourth case keeps Scar's speed but makes lion births and deaths ten times faster (b = 7, d = 6), which leaves z*, kH and hL unchanged.*)


hRise[t_, hHold_, speed_] := Min[1. + speed 1.9 Max[t - 20, 0]/20, hHold];   (* speed 1 is Scar's rise *)
holdEnd[hHold_, speed_] := 20 + 20/speed + 400;
holdRun[hHold_, speed_, lionPace_ : 1] := NDSolveValue[{
    zz'[t] == zz[t] (1 - zz[t]/kN) - zz[t] ll[t]/(1 + zz[t]) - hRise[t, hHold, speed] zz[t]^2/(eN^2 + zz[t]^2),
    ll'[t] == lionPace ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[1.],
    WhenEvent[ll[t] < 0.01, ll[t] -> 0]}, {zz, ll}, {t, 0, holdEnd[hHold, speed]}, MaxSteps -> Infinity];
endState[hHold_, speed_, lionPace_ : 1] := With[{s = holdRun[hHold, speed, lionPace]}, Through[s[holdEnd[hHold, speed]]]];
holdLevels = Range[1.5, 2.9, 0.05];
cases = {{1., 1.}, {0.1, 1.}, {0.01, 1.}, {1., 10.}};
caseNames = {"Scar's speed", "10 times slower", "100 times slower", "Scar's speed, lions 10 times faster"};
rateRuns = Table[{hH, endState[hH, c[[1]], c[[2]]]}, {c, cases}, {hH, holdLevels}];
lionLoss[run_] := SelectFirst[run, #[[2, 2]] == 0 &][[1]];
herdCollapse[run_] := SelectFirst[run, #[[2, 1]] < 3 &][[1]];
Grid[Prepend[Table[{caseNames[[i]], lionLoss[rateRuns[[i]]], herdCollapse[rateRuns[[i]]]}, {i, Length[cases]}],
   {"case", "lions lost if the rise stops at h \[GreaterEqual]", "herds collapse if it stops at h \[GreaterEqual]"}], Frame -> All]


{"static thresholds hL and hUp" -> {hL, hUp},
 "end state when Scar's rise stops at 1.5, 1.7, 1.8 and 2.0" -> (Select[rateRuns[[1]], MemberQ[{1.5, 1.7, 1.8, 2.}, Round[#[[1]], 0.01]] &])}


figRate = Show[
  ParametricPlot[{Hfun[z, kN, eN], z}, {z, 0.25, kN}, PlotStyle -> Directive[GrayLevel[0.85], Thickness[0.012]]],
  Plot[zStar, {h, 0, hL}, PlotStyle -> Directive[cLion, Thickness[0.008]]],
  ListLinePlot[Table[{#[[1]], #[[2, 1]]} & /@ rateRuns[[i]], {i, 3}],
   PlotStyle -> {Directive[cAlert, Thick], Directive[GrayLevel[0.3], Thick], Directive[GrayLevel[0.6], Thick, Dashed]},
   PlotMarkers -> {Automatic, 7}, PlotLegends -> lineKey[{"Scar's speed", "10 times slower", "100 times slower"}]],
  Graphics[{Dashed, cGrey, Line[{{hL, 0}, {hL, 10.5}}], Line[{{hUp, 0}, {hUp, 10.5}}],
    Black, Text[note["hL"], {hL, 10.2}, {1.2, 0}], Text[note["hUp"], {hUp, 10.2}, {-1.2, 0}]}],
  PlotRange -> {{1.4, 3}, {0, 10.5}}, AspectRatio -> 0.75,
  FrameLabel -> {"level at which the rise stops, h", "final herd density z"}]


(* ::Text:: *)
(*The grey S-curve and the orange line are the equilibria of sections 2 and 3. At Scar's speed the lions cannot shrink fast enough. Too many lions plus the new hyenas drive the herds below the saddle, so the herds collapse whenever the rise stops at h = 1.8 or above, far below hUp, and the lions are lost from h = 1.65, far below hL. A rise ten times slower moves both points up to about 2.4. Only a rise a hundred times slower, or lions that breed and die ten times faster, recovers the static thresholds. The equilibrium thresholds are therefore upper bounds. How fast hyena numbers grow matters as much as how high they go.*)


(* ::Section:: *)
(*8. Early warning: critical slowing down*)


healthyState[h_] := If[h < hL, {zStar, lStar[h]},
   {Max[z /. NSolve[Hfun[z, kN, eN] == h && 0 < z < kN, z, Reals]], 0.}];
(* before hL: the slowest mode of the herd-lion state. After hL the lions are gone and the Jacobian is
   triangular, so J11 is the herds' own return rate and J22 the rate at which a few added lions die out. *)
slowest[h_] := 1/Min[Abs[Re[Eigenvalues[J4[h][healthyState[h]]]]]];
herdsAlone[h_] := 1/Abs[J4[h][healthyState[h]][[1, 1]]];
fewLions[h_] := 1/Abs[J4[h][healthyState[h]][[2, 2]]];
hBefore = Range[0.5, hL - 0.002, 0.005];
hAfter = Union[Range[hL + 0.002, hUp - 0.01, 0.005], hUp - 10.^Range[-2, -5, -0.25]];
retTime = {Table[{h, slowest[h]}, {h, hBefore}], Table[{h, herdsAlone[h]}, {h, hAfter}], Table[{h, fewLions[h]}, {h, hAfter}]};
figWarn = Show[ListLogPlot[retTime, Joined -> True,
   PlotStyle -> {Directive[Black, Thick], Directive[cZebra, Thick], Directive[cLion, Thick, Dashed]},
   PlotLegends -> lineKey[{"herds and lions", "herds alone", "a few lions added"}],
   FrameLabel -> {"hyena pressure h", "return time after a small disturbance (\[Tau])"},
   PlotRange -> {{0.5, 2.8}, {1, 10^4}}],
  Graphics[{Dashed, cGrey, Line[{{hL, Log[1]}, {hL, Log[10^4]}}], Line[{{hUp, Log[1]}, {hUp, Log[10^4]}}],
    Black, Text[note["hL"], {hL, Log[1.7]}, {1.3, 0}], Text[note["hUp"], {hUp, Log[1.7]}, {-1.3, 0}]}]]


{"slow-down factor at h = 2.3 compared with h = 1" ->
  (1/Min[Abs[Re[Eigenvalues[J4[2.3][healthyState[2.3]]]]]])/(1/Min[Abs[Re[Eigenvalues[J4[1.][healthyState[1.]]]]]])}


(* ::Text:: *)
(*Close to each threshold the healthy state recovers ever more slowly from small knocks. Below hL herds and lions return together, and their slowest mode slows down without limit as the lions disappear (black). Above hL the lions are gone. The herds alone still recover quickly until h is close to hUp, where their return time also diverges (blue). A few lions added back die out ever more slowly as h falls towards hL (orange dashed). This is the generic early-warning signal of an approaching tipping point (Scheffer et al. 2009). The lions give the earlier warning, long before herd numbers change.*)


(* ::Section:: *)
(*9. Ensemble: how uncertain are the thresholds?*)


(* ::Text:: *)
(*k and e are drawn within \[PlusMinus]10% of their nominal values and b and d within \[PlusMinus]5%, giving 500 members. Each member's thresholds come from the analytic results above.*)


SeedRandom[5];
mc = Table[With[{k = kN RandomReal[{0.9, 1.1}], e = eN RandomReal[{0.9, 1.1}],
     b = bN RandomReal[{0.95, 1.05}], d = dN RandomReal[{0.95, 1.05}]},
    Join[Take[folds[k, e], 2], {If[b > d && d/(b - d) < k, Hfun[d/(b - d), k, e], 0.]}]], {500}];
thr = <|"recovery hDown" -> DeleteMissing[mc[[All, 1]]], "collapse hUp" -> DeleteMissing[mc[[All, 2]]],
   "lion loss hL" -> Select[mc[[All, 3]], # > 0 &]|>;
Grid[Prepend[KeyValueMap[{#1, Length[#2], Quantile[#2, 0.05], Median[#2], Quantile[#2, 0.95]} &, thr],
   {"threshold", "members", "5%", "median", "95%"}], Frame -> All]


figMC = Histogram[Values[thr], {0.025}, ChartStyle -> {cZebra, cAlert, cLion},
  ChartLegends -> swatchKey[Keys[thr]], Frame -> True, FrameLabel -> {"hyena pressure h", "ensemble members"},
  BaseStyle -> {FontFamily -> "Arial", FontSize -> 16}, ImageSize -> 450]


(* ::Text:: *)
(*Read as management targets: to be 95% confident of avoiding collapse, keep h below the 5% quantile of hUp. To be 95% confident that collapsed herds recover, push h below the 5% quantile of hDown. Lion loss is the least certain threshold, because z* = d/(b - d) depends on the small difference b - d, so keeping the lions with 95% confidence needs h below its much lower 5% quantile. The members without a lion-loss value are those where lions are not viable at all (b \[LessEqual] d or z* \[GreaterEqual] k). These are equilibrium thresholds, so section 7 applies: a fast rise in h tips the system earlier.*)


(* ::Section:: *)
(*10. Cross-check with the hand-written RKF45*)


(* ::Text:: *)
(*A start at z = 4, l = 1 with h = 2.2 lies in the collapse basin, so this run passes through the whole crash.*)


rk = rkf45[Function[{t, u}, rhs4[2.2][u]], {4., 1.}, {0, 200}, 1.*^-10];
sRef = NDSolveValue[{zz'[t] == rhs4[2.2][{zz[t], ll[t]}][[1]], ll'[t] == rhs4[2.2][{zz[t], ll[t]}][[2]],
    zz[0] == 4., ll[0] == 1.}, {zz, ll}, {t, 0, 200}, PrecisionGoal -> 10, AccuracyGoal -> 10, MaxSteps -> Infinity];
{"end state" -> Last[rk["u"]],
 "max |RKF45 - NDSolve| on [0, 200]" -> Max[Norm /@ (rk["u"] - Transpose[{sRef[[1]] /@ rk["t"], sRef[[2]] /@ rk["t"]}])]}


(* ::Section:: *)
(*11. Animation of the hysteresis loop*)


hRamp[t_] := If[t < 300, 1. + 1.9 t/300, 2.9 - 1.9 (t - 300)/300];
ramp = NDSolveValue[{zz'[t] == zz[t] (1 - zz[t]/kN) - zz[t] ll[t]/(1 + zz[t]) - hRamp[t] zz[t]^2/(eN^2 + zz[t]^2),
    ll'[t] == ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[1.],
    WhenEvent[ll[t] < 0.01, ll[t] -> 0]}, {zz, ll}, {t, 0, 600}, MaxSteps -> Infinity];
sBack = ParametricPlot[{Hfun[z, kN, eN], z}, {z, 0.25, kN}, PlotStyle -> Directive[GrayLevel[0.85], Thickness[0.012]],
   PlotRange -> {{0, 3.2}, {0, 10.5}}, AspectRatio -> 0.75, FrameLabel -> {"hyena pressure h", "herd density z"}];
frames = Table[Show[sBack,
    ListLinePlot[Table[{hRamp[s], ramp[[1]][s]}, {s, 0, tt, 1}], PlotStyle -> Directive[cHyena, Thick]],
    Graphics[{PointSize[0.025], cZebra, Point[{hRamp[tt], ramp[[1]][tt]}]}],
    PlotLabel -> Row[{"\[Tau] = ", tt, "   h = ", NumberForm[hRamp[tt], {3, 2}],
       "   lions l = ", NumberForm[ramp[[2]][tt], {3, 2}]}]], {tt, 5, 600, 10}];
Export[FileNameJoin[{$animDir, "hyena_hysteresis.gif"}], frames, "DisplayDurations" -> 0.1];
ListAnimate[frames]


(* ::Section:: *)
(*12. Interactive exploration*)


Manipulate[
 Module[{s = NDSolveValue[{zz'[t] == rhs4[h][{zz[t], ll[t]}][[1]], ll'[t] == rhs4[h][{zz[t], ll[t]}][[2]],
      zz[0] == z0, ll[0] == l0}, {zz, ll}, {t, 0, 300}]},
  Show[StreamPlot[rhs4[h][{z, l}], {z, 0, 10}, {l, 0, 3}, StreamStyle -> GrayLevel[0.85]],
   ContourPlot[{rhs4[h][{z, l}][[1]] == 0, bN z/(1 + z) - dN == 0}, {z, 0.01, 10}, {l, 0, 3},
    ContourStyle -> {cZebra, cLion}],
   ParametricPlot[{s[[1]][t], s[[2]][t]}, {t, 0, 300}, PlotStyle -> Black],
   PlotRange -> {{0, 10}, {0, 3}}, FrameLabel -> {"z", "l"}]],
 {{h, 2.2, "hyena pressure h"}, 0, 3}, {{z0, 6., "z0"}, 0.1, 10}, {{l0, 0.3, "l0"}, 0, 3}]


(* ::Section:: *)
(*13. Export, interventions and limitations*)


exportFig["fig04_hy_scurve", figS];
exportFig["fig04_hy_cusp", figCusp];
exportFig["fig04_hy_hysteresis", figHyst];
exportFig["fig04_hy_basins", figBasin];
exportFig["fig04_hy_scenarios", figScen];
exportFig["fig04_hy_rate", figRate];
exportFig["fig04_hy_warning", figWarn];
exportFig["fig04_hy_thresholds", figMC];


(* ::Item:: *)
(*Prevention is cheaper than cure. Keeping hyena pressure below hUp costs nothing in recovery time. Because lions adjust slowly, a fast rise in hyena numbers tips the system well below hUp, so the rate of change has to be limited as well as the level. Once the herds collapse, h must be pushed well below hDown, a far larger effort.*)


(* ::Item:: *)
(*Watch the lions, not the herds. Herd numbers stay flat while lion numbers fall, so a falling lion count is the earliest visible warning.*)


(* ::Item:: *)
(*Restore in the right order. Bring the herds above the saddle first, then reintroduce lions gradually. A large pride released at once re-triggers the collapse.*)


(* ::Item:: *)
(*Limitations. Hyena numbers are imposed rather than modelled, the landscape is a single well-mixed patch, and the 0.01 quasi-extinction rule stands in for demographic stochasticity.*)
