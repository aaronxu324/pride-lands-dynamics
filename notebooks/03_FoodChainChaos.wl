(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 03. The circle of life: grass, herds, lions and chaos*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*Mufasa's circle of life is a food chain. Grass feeds the herds, and the herds feed the lions. Adding grass as a living third population turns the two-species model of notebook 02 into the three-species food chain of Hastings and Powell (1991). It also lifts the Poincar\:00e9-Bendixson restriction, so chaos becomes possible.*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];
Get[FileNameJoin[{$nbDir, "solvers.wl"}]];


(* ::Section:: *)
(*1. Assumptions and dimensional model*)


(* ::Item:: *)
(*Grass G regrows logistically at rate R0 up to a maximum standing crop K0.*)


(* ::Item:: *)
(*Herds Z graze with a saturating (type II) response F1(G) = A1 G/(B1 + G). C1 converts grass eaten into herd biomass.*)


(* ::Item:: *)
(*Lions L hunt herds with a saturating response F2(Z) = A2 Z/(B2 + Z). C2 converts kills into new lions.*)


(* ::Item:: *)
(*Herds and lions die at constant rates D1 and D2. There are still no seasons, space or other species.*)


F1[G_] := A1 G/(B1 + G); F2[Z_] := A2 Z/(B2 + Z);
dimRHS = {R0 G (1 - G/K0) - C1 F1[G] Z, F1[G] Z - F2[Z] L - D1 Z, C2 F2[Z] L - D2 L};


(* ::Section:: *)
(*2. Nondimensionalisation*)


(* ::Text:: *)
(*Scale time by the grass regrowth rate, \[Tau] = R0 t. Here one unit of \[Tau] is the grass regrowth time, not the herds' growth time used in notebooks 01, 02, 04 and 05. Scale grass by its standing crop, g = G/K0, herds by z = C1 Z/K0 and lions by l = C1 L/(C2 K0). Ten parameters collapse to six groups. Hastings and Powell write the three levels x, y and z. Here they are g, z and l, the same letters as in the other notebooks.*)


ndRules = {G -> K0 g, Z -> K0 z/C1, L -> C2 K0 l/C1};
(* Block keeps the six groups symbolic, even if this cell is run again after section 3 gives them values *)
Block[{a1, a2, b1, b2, d1, d2},
 nd = Simplify[{dimRHS[[1]]/(R0 K0), C1 dimRHS[[2]]/(R0 K0), C1 dimRHS[[3]]/(R0 C2 K0)} /. ndRules];
 groups = {a1 -> A1 K0/(R0 B1), b1 -> K0/B1, a2 -> A2 C2 K0/(C1 R0 B2), b2 -> K0/(C1 B2),
   d1 -> D1/R0, d2 -> D2/R0};
 target = {g (1 - g) - a1 g z/(1 + b1 g), a1 g z/(1 + b1 g) - a2 z l/(1 + b2 z) - d1 z,
   a2 z l/(1 + b2 z) - d2 l};
 Simplify[nd - (target /. groups)]]


(* ::Text:: *)
(*A zero vector confirms the scaling. b1 = K0/B1 measures how much grass the land can hold relative to the herds' half-saturation level, so it is the enrichment parameter of this model.*)


(* ::Section:: *)
(*3. Parameters and equilibria*)


(* ::Text:: *)
(*The standard values of Hastings and Powell (1991) are used: a1 = 5, a2 = 0.1, b2 = 2, d1 = 0.4, d2 = 0.01, with b1 between 2 and 6.2. They describe a generic three-level chain, so the mapping onto grass, zebra and lions is qualitative. With d2 much smaller than d1 the lions are the slowest level of the chain, which separates a fast grass-herd cycle from a slow lion cycle.*)


a1 = 5.; a2 = 0.1; b2 = 2.; d1 = 0.4; d2 = 0.01;
hpRHS[b1_][{g_, z_, l_}] := {g (1 - g) - a1 g z/(1 + b1 g),
   a1 g z/(1 + b1 g) - a2 z l/(1 + b2 z) - d1 z, a2 z l/(1 + b2 z) - d2 l};
jacHP[b1_][{g_, z_, l_}] := Module[{p1, p2, p3},
   D[hpRHS[b1][{p1, p2, p3}], {{p1, p2, p3}}] /. {p1 -> g, p2 -> z, p3 -> l}];
hpSol[b1_, u0_, T_, pg_ : 10] := NDSolveValue[{
    Thread[{g'[t], z'[t], l'[t]} == hpRHS[b1][{g[t], z[t], l[t]}]],
    g[0] == u0[[1]], z[0] == u0[[2]], l[0] == u0[[3]]}, {g, z, l}, {t, 0, T},
   PrecisionGoal -> pg, AccuracyGoal -> pg, MaxSteps -> Infinity];
u0hp = {0.76, 0.16, 9.9};


eqs = NSolve[hpRHS[3.][{g, z, l}] == {0, 0, 0} && g >= 0 && z >= 0 && l >= 0, {g, z, l}, Reals];
Grid[Prepend[Table[{{g, z, l} /. e, Eigenvalues[jacHP[3.][{g, z, l} /. e]]}, {e, eqs}],
   {"equilibrium (g, z, l)", "eigenvalues"}], Frame -> All]


(* ::Text:: *)
(*Every equilibrium is unstable at b1 = 3. The coexistence point is a saddle-focus: trajectories spiral out of it in one plane and are drawn back towards it along another direction. This stretch-and-fold mechanism is what produces chaos.*)


(* ::Section:: *)
(*4. Time series and the strange attractor*)


burn = hpSol[3., u0hp, 2000];
base = Through[burn[2000]];   (* a point already on the attractor *)
att = hpSol[3., base, 3000];
figTS = Plot[Evaluate[{att[[1]][t], 4 att[[2]][t], att[[3]][t]/10}], {t, 0, 1500},
  PlotStyle -> {cGrass, cZebra, cLion}, PlotPoints -> 2000,
  PlotLegends -> lineKey[{"grass g", "herds 4z", "lions l/10"}],
  FrameLabel -> {"time \[Tau]", "scaled density"}, ImageSize -> 650]


figAttractor = ParametricPlot3D[Through[att[t]], {t, 0, 3000}, PlotPoints -> 4000,
  PlotStyle -> Directive[cLion, Thickness[0.0015]],
  AxesLabel -> {"grass g", "herds z", "lions l"}, BoxRatios -> {1, 1, 1}, ImageSize -> 420,
  ViewPoint -> {-1.8, -2.4, 1.2}]


(* ::Text:: *)
(*Fast grass-herd oscillations ride on a slow lion cycle. Each lion cycle differs from the last and none ever repeats exactly. The trajectory traces the teacup-shaped strange attractor reported by Hastings and Powell.*)


(* ::Text:: *)
(*How long is the slow lion cycle in years? Time here is scaled by the grass regrowth rate, so d2 = D2/R0. Taking the lion death rate of notebooks 01 and 02, D2 = d r = 0.6 \[Times] 0.105 per year, fixes R0 and so the length of one unit of \[Tau]. The cycle length is the mean time between the deep lion troughs of the smoothed series.*)


lionDeath = 0.6*2.884*^-4*365.25;   (* per year *)
tauYears = d2/lionDeath;            (* one unit of tau in years *)
lionSeries = Table[att[[3]][t], {t, 0, 3000, 1.}];
lionPeriod = N@Mean[Differences[FindPeaks[-GaussianFilter[lionSeries, 15], 5][[All, 1]]]];
{"one unit of tau in days" -> 365.25 tauYears, "slow lion cycle (tau)" -> lionPeriod,
 "slow lion cycle (years)" -> lionPeriod tauYears}


(* ::Section:: *)
(*5. Bifurcation diagram: route to chaos*)


(* ::Text:: *)
(*Lions peak when herds fall through z_c = d2/(a2 - b2 d2), where the lions' net growth changes sign. WhenEvent records l at every such crossing after a transient, giving the sequence of lion maxima for each b1.*)


zc = d2/(a2 - b2 d2);
lionMaxima[b1_, tTrans_, tRun_] := Module[{res, sol},
   res = Reap[sol = NDSolve[{Thread[{g'[t], z'[t], l'[t]} == hpRHS[b1][{g[t], z[t], l[t]}]],
        g[0] == u0hp[[1]], z[0] == u0hp[[2]], l[0] == u0hp[[3]],
        WhenEvent[z[t] < zc, If[t > tTrans, Sow[l[t]]]]}, {g, z, l}, {t, 0, tTrans + tRun},
       PrecisionGoal -> 8, AccuracyGoal -> 8, MaxSteps -> Infinity]];
   If[res[[2]] === {}, {l[tTrans + tRun] /. First[sol]}, First[res[[2]]]]];
b1Grid = Range[2.0, 3.2, 0.005];
bif = Monitor[Table[{b1, #} & /@ lionMaxima[b1, 3000, 2000], {b1, b1Grid}], b1];


figBif = ListPlot[Flatten[bif, 1], PlotStyle -> Directive[Black, PointSize[0.003]],
  FrameLabel -> {"enrichment of the grassland b1", "successive lion maxima"}, ImageSize -> 650]


(* ::Text:: *)
(*For b1 = 2 the chain settles to a steady state. A Hopf bifurcation near b1 \[TildeTilde] 2.1 creates a single lion cycle, which then period-doubles. From about b1 \[TildeTilde] 2.4 the maxima spread into bands. This is chaos, interrupted by periodic windows where the Lyapunov exponent of section 7 returns to zero. At b1 = 3 the dynamics are chaotic. As in notebook 02, enriching the base of the chain destabilises it.*)


(* ::Section:: *)
(*6. Return map of lion maxima*)


lionPeaks = lionMaxima[3., 3000, 20000];
figReturn = ListPlot[Partition[lionPeaks, 2, 1], PlotStyle -> Directive[cLion, PointSize[0.008]],
  FrameLabel -> {"lion maximum n", "lion maximum n + 1"}, AspectRatio -> 1, ImageSize -> 380]


(* ::Text:: *)
(*Successive maxima fall on thin curves instead of filling the plane. The three-dimensional flow behaves like a one-dimensional map, the signature of low-dimensional deterministic chaos rather than noise. The hump on the upper branch is the fold that stretches and folds nearby states, the same mechanism as the logistic map from week 6.*)


(* ::Section:: *)
(*7. Largest Lyapunov exponent*)


(* ::Text:: *)
(*A tangent vector w is carried along the trajectory by the linearised equations w' = J w. Every \[CapitalDelta]\[Tau] = 10 its length is recorded and it is reset to unit length. The running mean of log growth converges to the largest Lyapunov exponent \[Lambda]1 (Benettin et al. 1980). \[Lambda]1 > 0 means nearby states separate exponentially, which is chaos.*)


lyapunovRun[b1_, T_, dt_ : 10] := Module[{u, w, s = 0., n, sol},
   u = Through[hpSol[b1, u0hp, 2000][2000]]; w = {1., 1., 1.}/Sqrt[3.];
   Table[sol = NDSolveValue[{
        Thread[{u1'[t], u2'[t], u3'[t]} == hpRHS[b1][{u1[t], u2[t], u3[t]}]],
        Thread[{w1'[t], w2'[t], w3'[t]} == jacHP[b1][{u1[t], u2[t], u3[t]}] . {w1[t], w2[t], w3[t]}],
        u1[0] == u[[1]], u2[0] == u[[2]], u3[0] == u[[3]],
        w1[0] == w[[1]], w2[0] == w[[2]], w3[0] == w[[3]]},
       {u1[dt], u2[dt], u3[dt], w1[dt], w2[dt], w3[dt]}, {t, 0, dt},
       PrecisionGoal -> 9, AccuracyGoal -> 9];
    u = sol[[1 ;; 3]]; w = sol[[4 ;; 6]]; n = Norm[w]; s += Log[n]; w = w/n;
    {i dt, s/(i dt)}, {i, Round[T/dt]}]];
runs = {lyapunovRun[3., 20000], lyapunovRun[2.2, 20000], lyapunovRun[2.0, 20000]};
{"lambda1, b1 = 3.0 (chaos)" -> Last[runs[[1]]][[2]],
 "lambda1, b1 = 2.2 (cycle)" -> Last[runs[[2]]][[2]],
 "lambda1, b1 = 2.0 (steady)" -> Last[runs[[3]]][[2]]}


figLyapConv = ListLinePlot[runs, PlotStyle -> {cAlert, cZebra, cGrass},
  PlotLegends -> lineKey[{"b1 = 3.0, chaos", "b1 = 2.2, limit cycle", "b1 = 2.0, steady state"}],
  FrameLabel -> {"averaging time \[Tau]", "running estimate of \[Lambda]1"},
  PlotRange -> {{0, 20000}, {-0.03, 0.03}}, GridLines -> {None, {0}}]


lamCurve = Monitor[Table[{b1, Last[lyapunovRun[b1, 10000]][[2]]}, {b1, 2.0, 3.2, 0.05}], b1];
figLyapB1 = ListLinePlot[lamCurve, PlotMarkers -> Automatic, PlotStyle -> cAlert,
  FrameLabel -> {"enrichment of the grassland b1", "\[Lambda]1"}, GridLines -> {None, {0}}]


(* ::Section:: *)
(*8. Sensitivity to initial conditions and to solver tolerance*)


(* ::Text:: *)
(*Twenty herds-and-lions worlds start within 10^-6 of the same point on the attractor. Their RMS spread grows exponentially at the rate \[Lambda]1 until it saturates at the size of the attractor. The same growth appears when one trajectory is computed twice with tolerances 10^-6 and 10^-12. Round-off and truncation error behave exactly like a tiny perturbation of the initial state.*)


SeedRandom[4];
cloud = Table[hpSol[3., base + 10^-6 RandomReal[{-1, 1}, 3], 3000], {20}];
tg = Range[0, 3000, 2];
spread = Table[With[{pts = Through[#[tt]] & /@ cloud},
    {tt, Sqrt[Mean[Total[(# - Mean[pts])^2] & /@ pts]]}], {tt, tg}];
sLo = hpSol[3., base, 3000, 6]; sHi = hpSol[3., base, 3000, 12];
tolDiff = Table[{tt, Abs[sLo[[3]][tt] - sHi[[3]][tt]] + 10^-16}, {tt, tg}];
lam = Last[runs[[1]]][[2]];
figDiverge = Show[ListLogPlot[{spread, tolDiff}, Joined -> True, PlotStyle -> {cLion, cZebra},
   PlotLegends -> lineKey[{"spread of 20 nearby starts", "tolerance 1e-6 vs 1e-12"}],
   FrameLabel -> {"time \[Tau]", "separation"}, PlotRange -> {10^-8, 10}, ImageSize -> 600],
  LogPlot[2 10^-6 Exp[lam t], {t, 0, 1800}, PlotStyle -> Directive[Black, Dashed]]]


tPredict = Log[0.1/10^-6]/lam;
tCensus = Log[10.]/lam;   (* a 1% error in lion density (about 0.1 when l is near 10) growing to 10% *)
{"predictability horizon for a 10^-6 error to reach 0.1 (tau)" -> tPredict, "in years" -> tPredict tauYears,
 "time for a 1% error in lion density to reach 10% (tau)" -> tCensus, "in years" -> tCensus tauYears}


(* ::Text:: *)
(*The dashed line is growth at the measured \[Lambda]1. Even a starting error of one part in a million grows to 0.1 within about 1700 \[Tau], and a realistic census error of 1% grows tenfold in about 330 \[Tau]. The attractor itself is the same in every run, so long-run statistics stay predictable even when the trajectory is not.*)


(* ::Section:: *)
(*9. Cross-check with the hand-written RKF45*)


(* ::Text:: *)
(*Over 200 time units nearby trajectories have not yet separated much, so the two solvers can be compared directly on the chaotic attractor.*)


rk = rkf45[Function[{t, u}, hpRHS[3.][u]], base, {0, 200}, 1.*^-10];
sRef = hpSol[3., base, 200];
"max |RKF45 - NDSolve| on [0, 200]" -> Max[Norm /@ (rk["u"] - (Through[sRef[#]] & /@ rk["t"]))]


(* ::Section:: *)
(*10. Animation of the ensemble on the attractor*)


attGrey = ParametricPlot3D[Through[att[t]], {t, 0, 3000}, PlotPoints -> 3000,
   PlotStyle -> Directive[GrayLevel[0.8], Thickness[0.001]], BoxRatios -> {1, 1, 1},
   AxesLabel -> {"grass", "herds", "lions"}, ViewPoint -> {-1.8, -2.4, 1.2}, ImageSize -> 420];
frames = Table[Show[attGrey, Graphics3D[{cLion, PointSize[0.015],
      Point[Through[#[tt]] & /@ cloud]}], PlotLabel -> Row[{"\[Tau] = ", tt}]], {tt, 0, 3000, 50}];
Export[FileNameJoin[{$animDir, "hp_ensemble_spreading.gif"}], frames, "DisplayDurations" -> 0.12];
ListAnimate[frames]


(* ::Section:: *)
(*11. Interactive exploration*)


Manipulate[
 ParametricPlot3D[Evaluate[Through[hpSol[b1v, u0hp, 2500][t]]], {t, 1000, 2500},
  PlotPoints -> 1500, BoxRatios -> {1, 1, 1}, AxesLabel -> {"g", "z", "l"},
  PlotStyle -> cLion, PlotLabel -> Row[{"b1 = ", b1v}]],
 {{b1v, 3., "b1"}, 2., 6.2}, ContinuousAction -> False]


(* ::Section:: *)
(*12. Export and limitations*)


exportFig["fig03_hp_timeseries", figTS];
exportFig["fig03_hp_attractor", figAttractor];
exportFig["fig03_hp_bifurcation", figBif];
exportFig["fig03_hp_returnmap", figReturn];
exportFig["fig03_hp_lyap_convergence", figLyapConv];
exportFig["fig03_hp_lyap_b1", figLyapB1];
exportFig["fig03_hp_divergence", figDiverge];


(* ::Item:: *)
(*Parameters are generic, not fitted to the Serengeti, so the results are qualitative. Chaos exists in this model, but that does not mean real lion numbers are chaotic.*)


(* ::Item:: *)
(*There is no external threat yet. Notebook 04 brings in Scar's hyenas.*)
