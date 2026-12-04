(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 00. Numerical solvers and their accuracy*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*This notebook builds the three integrators used throughout the project (explicit Euler, classical fourth-order Runge-Kutta, and the adaptive Runge-Kutta-Fehlberg 4(5) method) and tests them before any ecology is trusted to them.*)


(* ::Text:: *)
(*The test problem is the dimensionless Lotka-Volterra system from notebook 01. It has an exact conserved quantity H, so any drift in H is numerical error that we can measure directly.*)


(* ::Text:: *)
(*Run order. Evaluate this notebook first (Evaluation > Evaluate Notebook). Figures are written to the figures folder next to the notebooks folder.*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];


(* ::Section:: *)
(*1. The integrators*)


(* ::Text:: *)
(*Each method advances u' = f(t, u). The Euler and RK4 steps are marched with a fixed step \[CapitalDelta]\[Tau]. RKF45 takes a 4th-order and an embedded 5th-order step from the same six evaluations of f. Their difference estimates the local error, which sets the next step size. The same definitions are saved in solvers.wl and loaded by the later notebooks.*)


(* one explicit Euler step, first order *)
eulerStep[f_, t_, u_, dt_] := u + dt f[t, u];

(* one classical Runge-Kutta step, fourth order *)
rk4Step[f_, t_, u_, dt_] := Module[{k1, k2, k3, k4},
   k1 = f[t, u];
   k2 = f[t + dt/2, u + dt k1/2];
   k3 = f[t + dt/2, u + dt k2/2];
   k4 = f[t + dt, u + dt k3];
   u + dt (k1 + 2 k2 + 2 k3 + k4)/6];

(* march any one-step method with a fixed step dt; returns {{t, u}, ...} *)
fixedStepSolve[step_, f_, u0_, {t0_, t1_}, dt_] :=
  NestList[{#[[1]] + dt, step[f, #[[1]], #[[2]], dt]} &, {N[t0], N[u0]}, Round[(t1 - t0)/dt]];


(* Runge-Kutta-Fehlberg 4(5) with adaptive step size (Fehlberg 1969) *)
rkf45[f_, u0_, {t0_, t1_}, tol_ : 1.*^-8, dt0_ : 0.01] := Module[
   {t = N[t0], u = N[u0], dt = N[dt0], k1, k2, k3, k4, k5, k6, u4, u5, err, nEval = 0, data},
   data = Last@Reap[
      Sow[{t, u}];
      While[t < t1 && dt > 1.*^-12,
       dt = Min[dt, t1 - t];
       k1 = f[t, u];
       k2 = f[t + dt/4, u + dt k1/4];
       k3 = f[t + 3 dt/8, u + dt (3 k1 + 9 k2)/32];
       k4 = f[t + 12 dt/13, u + dt (1932 k1 - 7200 k2 + 7296 k3)/2197];
       k5 = f[t + dt, u + dt (439/216 k1 - 8 k2 + 3680/513 k3 - 845/4104 k4)];
       k6 = f[t + dt/2, u + dt (-8/27 k1 + 2 k2 - 3544/2565 k3 + 1859/4104 k4 - 11/40 k5)];
       nEval += 6;
       u4 = u + dt (25/216 k1 + 1408/2565 k3 + 2197/4104 k4 - 1/5 k5);
       u5 = u + dt (16/135 k1 + 6656/12825 k3 + 28561/56430 k4 - 9/50 k5 + 2/55 k6);
       err = Max[Abs[u5 - u4]/(1 + Abs[u])];   (* mixed absolute and relative error *)
       If[err <= tol, t += dt; u = u4; Sow[{t, u}]];
       dt = dt Min[4., Max[0.1, 0.84 (tol/(err + 1.*^-300))^(1/4)]]]];
   data = First[data];
   <|"t" -> data[[All, 1]], "u" -> data[[All, 2]], "evaluations" -> nEval,
     "steps" -> Length[data] - 1|>];


(* ::Section:: *)
(*2. Test problem with an exact answer*)


(* ::Text:: *)
(*Dimensionless Lotka-Volterra (derived in notebook 01) with herds z and lions l: z' = z(1 - l), l' = \[Alpha] l (z - 1). Along every exact trajectory the quantity H = \[Alpha](z - ln z) + (l - ln l) stays constant, so the relative drift |H - H0|/H0 is a clean measure of accumulated error.*)


alpha = 1.;
lv = Function[{t, u}, {u[[1]] (1 - u[[2]]), alpha u[[2]] (u[[1]] - 1)}];
firstIntegral[{z_, l_}] := alpha (z - Log[z]) + (l - Log[l]);
u0 = {2., 1.}; H0 = firstIntegral[u0]; tEnd = 50;


solEuler = fixedStepSolve[eulerStep, lv, u0, {0, tEnd}, 0.01];
solRK4 = fixedStepSolve[rk4Step, lv, u0, {0, tEnd}, 0.1];
solRKF = rkf45[lv, u0, {0, tEnd}, 1.*^-8];
drift[ts_, us_] := Rest@Transpose[{ts, Abs[firstIntegral /@ us - H0]/H0}];
dEuler = drift[solEuler[[All, 1]], solEuler[[All, 2]]];
dRK4 = drift[solRK4[[All, 1]], solRK4[[All, 2]]];
dRKF = drift[solRKF["t"], solRKF["u"]];


(* ::Section:: *)
(*3. Long-run accuracy*)


figPhase = Legended[Show[
    ContourPlot[firstIntegral[{z, l}] == H0, {z, 0.2, 4}, {l, 0.2, 4},
     ContourStyle -> Directive[GrayLevel[0.3], Dashed, Thickness[0.006]]],
    ListLinePlot[solEuler[[All, 2]], PlotStyle -> cAlert],
    ListLinePlot[solRK4[[All, 2]], PlotStyle -> cZebra],
    FrameLabel -> {"herd density z", "lion density l"},
    PlotRange -> {{0, 4.2}, {0, 4.2}}, AspectRatio -> 1],
   Placed[LineLegend[{cAlert, cZebra, Directive[GrayLevel[0.3], Dashed]},
     {"Euler, \[CapitalDelta]\[Tau] = 0.01", "RK4, \[CapitalDelta]\[Tau] = 0.1", "exact orbit H = H0"}, LegendLayout -> "Row"], Below]]


figDrift = ListLogPlot[{dEuler, dRK4, dRKF}, Joined -> True,
  PlotStyle -> {cAlert, cZebra, cGrass},
  PlotLegends -> lineKey[{"Euler, \[CapitalDelta]\[Tau] = 0.01", "RK4, \[CapitalDelta]\[Tau] = 0.1", "RKF45, tol = 1e-8"}],
  FrameLabel -> {"time \[Tau]", "relative drift |H - H0|/H0"}, PlotRange -> {10^-13, 1}]


(* ::Text:: *)
(*Euler gains energy on every orbit, so the population cycle spirals outwards. After 50 time units H has drifted by about 8% even with \[CapitalDelta]\[Tau] = 0.01. RK4 with a step ten times larger and RKF45 both hold H to better than one part in a million. In an ecological model, Euler would invent a growing boom and bust that does not exist.*)


(* ::Section:: *)
(*4. Order of convergence*)


(* ::Text:: *)
(*The global error at \[Tau] = 10 is measured against a 32-digit reference solution. On log-log axes the slope gives the order of the method.*)


exact10 = With[{a = SetPrecision[alpha, 40]},
   NDSolveValue[{z'[t] == z[t] (1 - l[t]), l'[t] == a l[t] (z[t] - 1), z[0] == 2, l[0] == 1},
    {z[10], l[10]}, {t, 0, 10}, WorkingPrecision -> 32, PrecisionGoal -> 20,
    AccuracyGoal -> 20, MaxSteps -> Infinity]];
dts = 2.^-Range[2, 9];
errAt10[step_, dt_] := Norm[Last[fixedStepSolve[step, lv, u0, {0, 10}, dt]][[2]] - exact10];
errEuler = Table[{dt, errAt10[eulerStep, dt]}, {dt, dts}];
errRK4 = Table[{dt, errAt10[rk4Step, dt]}, {dt, dts}];
slope[data_] := LinearModelFit[Log10[data], x, x]["BestFitParameters"][[2]];
{"Euler order" -> slope[errEuler], "RK4 order" -> slope[errRK4]}


figOrder = ListLogLogPlot[{errEuler, errRK4}, Joined -> True, PlotMarkers -> Automatic,
  PlotStyle -> {cAlert, cZebra},
  PlotLegends -> lineKey[{Row[{"Euler, slope ", NumberForm[slope[errEuler], 3]}],
     Row[{"RK4, slope ", NumberForm[slope[errRK4], 3]}]}, {Right, Bottom}],
  FrameLabel -> {"step size \[CapitalDelta]\[Tau]", "error at \[Tau] = 10"}]


(* ::Section:: *)
(*5. Cost against accuracy*)


(* ::Text:: *)
(*Computational cost is counted in evaluations of f, which dominate the run time. Euler needs one per step, RK4 four and RKF45 six, but the adaptive method chooses its own step.*)


costEuler = Table[{10/dt, errAt10[eulerStep, dt]}, {dt, dts}];
costRK4 = Table[{4*10/dt, errAt10[rk4Step, dt]}, {dt, dts}];
costRKF = Table[With[{s = rkf45[lv, u0, {0, 10}, tol]},
    {s["evaluations"], Norm[Last[s["u"]] - exact10]}], {tol, 10.^-Range[3, 11]}];
figCost = ListLogLogPlot[{costEuler, costRK4, costRKF}, Joined -> True,
  PlotMarkers -> Automatic, PlotStyle -> {cAlert, cZebra, cGrass},
  PlotLegends -> lineKey[{"Euler", "RK4", "RKF45"}, {Right, Top}],
  FrameLabel -> {"evaluations of f", "error at \[Tau] = 10"}]


(* ::Text:: *)
(*For any target error below about 10^-3, RK4 and RKF45 are orders of magnitude cheaper than Euler. RKF45 also adapts to the dynamics, taking long steps on slow stretches of an orbit and short ones through the fast lion crash.*)


(* ::Section:: *)
(*6. Cross-check against NDSolve*)


solND = NDSolveValue[{z'[t] == z[t] (1 - l[t]), l'[t] == alpha l[t] (z[t] - 1),
    z[0] == u0[[1]], l[0] == u0[[2]]}, {z, l}, {t, 0, tEnd},
   PrecisionGoal -> 12, AccuracyGoal -> 12, InterpolationOrder -> All, MaxSteps -> Infinity];
"max |RKF45 - NDSolve|" -> Max[Norm /@ (solRKF["u"] -
     Transpose[{solND[[1]] /@ solRKF["t"], solND[[2]] /@ solRKF["t"]}])]


(* ::Section:: *)
(*7. Summary and figure export*)


Grid[Prepend[{
    {"Euler", "\[CapitalDelta]\[Tau] = 0.01", Length[solEuler] - 1, Length[solEuler] - 1, Max[dEuler[[All, 2]]]},
    {"RK4", "\[CapitalDelta]\[Tau] = 0.1", Length[solRK4] - 1, 4 (Length[solRK4] - 1), Max[dRK4[[All, 2]]]},
    {"RKF45", "tol = 1e-8", solRKF["steps"], solRKF["evaluations"], Max[dRKF[[All, 2]]]}},
   {"method", "setting", "steps", "evaluations of f", "max drift in H, \[Tau] in [0, 50]"}],
  Frame -> All, Background -> {None, {LightGray}}]


exportFig["fig00_solver_phase", figPhase];
exportFig["fig00_solver_drift", figDrift];
exportFig["fig00_solver_order", figOrder];
exportFig["fig00_solver_cost", figCost];


(* ::Text:: *)
(*Choice for the rest of the project. Trajectories are computed with NDSolve, whose adaptive error control is set to between 8 and 10 digits, and every later notebook checks one of its runs against the hand-written RKF45. Euler is never used for production runs.*)
