(* ::Package:: *)

(* ::Title:: *)
(*The Pride Lands 05. Winter is coming: seasons and droughts*)


(* ::Subtitle:: *)
(*Modelling and Simulation coursework, Dyson School of Design Engineering*)


(* ::Text:: *)
(*The savanna is never constant. Rain falls in wet seasons, and every few decades a drought cuts the grass. This notebook lets the carrying capacity of the hyena model (notebook 04) vary in time and asks three questions. Do the annual seasons drive the populations? Do seasons move the tipping points? Can a drought tip the Pride Lands into the barren state for good?*)


(* ::Section:: *)
(*Setup*)


ClearAll["Global`*"];
$nbDir = NotebookDirectory[];
Get[FileNameJoin[{$nbDir, "common.wl"}]];
Get[FileNameJoin[{$nbDir, "solvers.wl"}]];


(* ::Section:: *)
(*1. Model with a time-varying carrying capacity*)


(* ::Text:: *)
(*Same herds, lions and hyenas as notebook 04, but the enrichment k becomes k(\[Tau]). Two forms are used. Seasons are k(\[Tau]) = k0 (1 + \[Epsilon] sin(2\[Pi]\[Tau]/P)), with amplitude \[Epsilon] and period P. A drought is a pulse in which k drops by a fraction \[Delta] for a duration D and then returns to k0.*)


bN = 0.7; dN = 0.6; eN = 1.; k0 = 10.;
zStar = dN/(bN - dN);
rYear = 2.884*^-4*365.25;   (* herd growth rate per year (Fryxell et al. 2007), so one year = rYear units of tau *)
lStar[h_, k_] := (1 + zStar) (1 - zStar/k - h zStar/(eN^2 + zStar^2));
Hfun[z_, k_, e_] := (1 - z/k) (e^2 + z^2)/z;
foldsK[k_] := Module[{rts = Select[z /. NSolve[2 z^3 - k z^2 + eN^2 k == 0, z, Reals], 0 < # < k &]},
   If[Length[rts] == 2, {Hfun[Min[rts], k, eN], Hfun[Max[rts], k, eN]}, {Missing[], Missing[]}]];
box[t_, t0_, dur_] := UnitBox[(t - t0 - dur/2)/dur];   (* 1 during the drought, 0 otherwise *)


(* ::Section:: *)
(*2. Characteristic time scales*)


J2 = D[{z (1 - z/k0) - z l/(1 + z), l (bN z/(1 + z) - dN)}, {{z, l}}] /. {z -> zStar, l -> lStar[0, k0]};
ev = Eigenvalues[J2];
{"one year in units of tau" -> rYear,
 "natural period of the herd-lion oscillation (years)" -> 2 Pi/Abs[Im[ev[[1]]]]/rYear,
 "e-folding time of disturbances (years)" -> 1/Abs[Re[ev[[1]]]]/rYear,
 "damping ratio" -> Abs[Re[ev[[1]]]]/Abs[ev[[1]]]}


(* ::Text:: *)
(*One year is only 0.105 units of \[Tau], while the herd-lion system oscillates with a natural period of about 450 years and forgets a disturbance over about 74 years. The oscillation is heavily damped, with a damping ratio of about 0.7. The seasons are more than a thousand times faster than the populations' own rhythm.*)


(* ::Section:: *)
(*3. Frequency response: which climate cycles can the populations feel?*)


(* ::Text:: *)
(*Hyenas are left out here (h = 0). The carrying capacity swings by \[Epsilon] = 30% with period P, and the long-run swing in lion density is recorded for periods from one year to several thousand years.*)


forced[eps_, P_, T_] := NDSolveValue[{
    zz'[t] == zz[t] (1 - zz[t]/(k0 (1 + eps Sin[2 Pi t/P]))) - zz[t] ll[t]/(1 + zz[t]),
    ll'[t] == ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[0, k0]},
   {zz, ll}, {t, 0, T}, MaxSteps -> Infinity, PrecisionGoal -> 10, AccuracyGoal -> 10];
amp[P_] := Module[{T = Max[800., 10 P], s, ts},
   s = forced[0.3, P, T]; ts = Range[T - Max[300., 3 P], T, Min[P/30, 1.]];
   Max[s[[2]] /@ ts] - Min[s[[2]] /@ ts]];
res = Monitor[Table[{P/rYear, amp[P]}, {P, 10.^Range[-1, 2.7, 0.1]}], P];
natP = 2 Pi/Abs[Im[ev[[1]]]]/rYear;
figRes = Show[ListLogLogPlot[res, Joined -> True, PlotMarkers -> Automatic, PlotStyle -> cLion,
   FrameLabel -> {"forcing period (years)", "swing in lion density"}, PlotRange -> {{0.8, 6000}, {10^-5.5, 40}},
   FrameTicks -> {{Table[{10.^n, Which[n == 0, "1", n == 1, "10", True, Superscript[10, n]]}, {n, -5, 1}], None},
     {Automatic, None}}],
  Graphics[{Dashed, cGrey, Line[{{Log[1.], Log[10^-6]}, {Log[1.], Log[100.]}}],
    Line[{{Log[natP], Log[10^-6]}, {Log[natP], Log[100.]}}],
    Black, Text[note["annual seasons"], {Log[1.2], Log[12.]}, {-1, 0}],
    Text[note["natural period"], {Log[natP/1.2], Log[12.]}, {1, 0}]}]]
{"lion swing, annual seasons" -> amp[1. rYear], "10-year cycle" -> amp[10. rYear], "100-year cycle" -> amp[100. rYear]}


(* ::Text:: *)
(*The herd-lion system is a low-pass filter, like a heavily damped mass on a spring. Annual seasons move lion density by only about 2 \[Times] 10^-5 and decade-long cycles by about 2 \[Times] 10^-3. The swing falls about a hundredfold for every tenfold rise in forcing frequency, and with a damping ratio of 0.7 there is no visible resonant peak. Only climate swings lasting centuries, comparable with the natural period, drive large oscillations. On population time scales the seasons are felt only through their average effect.*)


(* ::Section:: *)
(*4. Averaging: seasons lower the effective carrying capacity*)


(* ::Text:: *)
(*When k(\[Tau]) varies much faster than the populations, they respond to the time average of each term. Only the crowding term z^2/k(\[Tau]) contains k, and the average of 1/(1 + \[Epsilon] sin \[Theta]) over a cycle is 1/\[Sqrt](1 - \[Epsilon]^2). Fast seasons therefore act like a constant effective carrying capacity k_eff = k0 \[Sqrt](1 - \[Epsilon]^2), which is always lower than the mean k0. The check below simulates herds alone, without lions or hyenas, with \[Epsilon] = 0.6 and a one-year period.*)


avgCheck = Module[{P = 1. rYear, s},
   s = NDSolveValue[{zz'[t] == zz[t] (1 - zz[t]/(k0 (1 + 0.6 Sin[2 Pi t/P]))), zz[0] == 5.}, zz, {t, 0, 200},
     MaxSteps -> Infinity];
   {"mean herd density, simulated" -> Mean[s /@ Range[150, 200, 0.001]], "k_eff predicted" -> k0 Sqrt[1 - 0.36]}]


hUpEps = Table[{eps, foldsK[k0 Sqrt[1 - eps^2]][[2]]}, {eps, Range[0, 0.8, 0.02]}];
hLEps = Table[{eps, Hfun[zStar, k0 Sqrt[1 - eps^2], eN]}, {eps, Range[0, 0.8, 0.02]}];
figHup = ListLinePlot[{hUpEps, hLEps}, PlotStyle -> {Directive[cAlert, Thick], Directive[cLion, Thick]},
  PlotLegends -> lineKey[{"herds collapse, hUp", "lions lost, hL"}, {Left, Bottom}],
  FrameLabel -> {"seasonal amplitude \[CurlyEpsilon]", "threshold hyena pressure"}, PlotRange -> {0, 2.8}]
{"hUp and hL without seasons" -> {hUpEps[[1, 2]], hLEps[[1, 2]]},
 "hUp and hL with eps = 0.5" -> {foldsK[k0 Sqrt[0.75]][[2]], Hfun[zStar, k0 Sqrt[0.75], eN]},
 "k_eff at eps = 0.8" -> k0 Sqrt[1 - 0.64]}


(* ::Text:: *)
(*A savanna with strong wet and dry seasons can tolerate fewer hyenas than one with the same mean rainfall spread evenly. With \[PlusMinus]50% seasonal swings the collapse threshold falls from 2.60 to 2.29. The lions are hit harder. Their threshold hL falls from 2.47 to 1.89, and at \[Epsilon] = 0.8 the effective carrying capacity k_eff = 6 equals z*, so lions cannot persist even without hyenas.*)


(* ::Section:: *)
(*5. Droughts: depth, duration and the safe operating space*)


(* ::Text:: *)
(*Each simulation starts in the healthy state at hyena pressure h. At \[Tau] = 20 the carrying capacity drops by \[Delta] for a duration D and then recovers. Lions below a density of 0.01 are treated as extinct, as in notebook 04. The end state 300 units later is classified as full recovery, herds recovered but lions lost, or collapse.*)


drought[h_, delta_, dur_] := Module[{t0 = 20., tEnd, s}, tEnd = t0 + dur + 300.;
   s = NDSolveValue[{
      zz'[t] == zz[t] (1 - zz[t]/(k0 (1 - delta box[t, t0, dur]))) - zz[t] ll[t]/(1 + zz[t]) - h zz[t]^2/(eN^2 + zz[t]^2),
      ll'[t] == ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[h, k0],
      WhenEvent[ll[t] < 0.01, ll[t] -> 0]}, {zz, ll}, {t, 0, tEnd}, MaxSteps -> Infinity];
   Which[s[[1]][tEnd] < 3, 0, s[[2]][tEnd] < 0.01, 1, True, 2]];
durList = {0.25, 0.5, 1, 2, 3, 5, 8, 12}; delList = Range[0, 0.7, 0.05];
droughtMap[h_] := Flatten[Table[{dur/rYear, 100 delta, drought[h, delta, dur]}, {delta, delList}, {dur, durList}], 1];
mapA = droughtMap[1.5]; mapB = droughtMap[2.2];
{"h = 1.5" -> Counts[mapA[[All, 3]]], "h = 2.2" -> Counts[mapB[[All, 3]]]}


cols = <|2 -> cZebra, 1 -> cLion, 0 -> cAlert|>;
mapPanel[h_, m_] := Show[Table[With[{pts = Select[m, #[[3]] == c &][[All, {1, 2}]]},
     If[pts === {}, Nothing, ListLogLinearPlot[pts, PlotStyle -> cols[c], PlotMarkers -> {"\[FilledSquare]", 15}]]], {c, {2, 1, 0}}],
   FrameLabel -> {"drought length (years)", "drop in carrying capacity (%)"},
   PlotLabel -> Row[{"hyena pressure h = ", h}], PlotRange -> {{Log[1.5], Log[160]}, {-3, 73}}];
figMapA = mapPanel[1.5, mapA]
figMapB = mapPanel[2.2, mapB]


(* ::Text:: *)
(*Blue squares mark full recovery, orange squares herds that recover without their lions, and red squares permanent collapse of the herds.*)


(* ::Text:: *)
(*With few hyenas (h = 1.5) the Pride Lands survive every drought tested, and only a drought that removes 65 to 70% of the grazing for over a century costs the lions. With h = 2.2, inside the bistable band of notebook 04, 48 of the 120 droughts tip the herds into permanent collapse. Duration matters as much as depth. Droughts of five years or less never tip the system, even at 70%, because the herds have no time to fall past the saddle. A 20% drought tips it once it lasts about 75 years, and a 60% drought after about 10.*)


(* ::Section:: *)
(*6. Intervention: hyena control during droughts*)


run[hBase_, hDrought_, delta_, dur_] := Module[{t0 = 20., tEnd = 20. + dur + 200.},
   NDSolveValue[{zz'[t] == zz[t] (1 - zz[t]/(k0 (1 - delta box[t, t0, dur]))) - zz[t] ll[t]/(1 + zz[t]) -
       (hBase + (hDrought - hBase) box[t, t0, dur]) zz[t]^2/(eN^2 + zz[t]^2),
     ll'[t] == ll[t] (bN zz[t]/(1 + zz[t]) - dN), zz[0] == zStar, ll[0] == lStar[hBase, k0],
     WhenEvent[ll[t] < 0.01, ll[t] -> 0]}, {zz, ll}, {t, 0, tEnd}, MaxSteps -> Infinity]];
sShort = run[2.2, 2.2, 0.4, 2.]; sLong = run[2.2, 2.2, 0.4, 5.]; sCtrl = run[2.2, 1.5, 0.4, 5.];
figControl = Plot[{sShort[[1]][t], sLong[[1]][t], sCtrl[[1]][t], 10 sCtrl[[2]][t]}, {t, 0, 120},
  PlotStyle -> {Directive[cZebra, Thick], Directive[cAlert, Thick], Directive[cHyena, Thick, Dashed],
    Directive[cLion, Thick]},
  PlotRange -> {0, 9}, FrameLabel -> {"time \[Tau] (1 unit \[TildeTilde] 9.5 years)", "density"},
  PlotLegends -> lineKey[{"herds, 19-year drought", "herds, 47-year drought",
     "herds, 47 years, hyenas cut", "lions \[Times] 10, hyenas cut"}],
  Epilog -> {Opacity[0.12], GrayLevel[0.3], Rectangle[{20, 0}, {25, 9}]}]


{"19-year drought, end state (z, l)" -> {sShort[[1]][222], sShort[[2]][222]},
 "47-year drought, end state" -> {sLong[[1]][225], sLong[[2]][225]},
 "47 years with hyena control, end state" -> {sCtrl[[1]][225], sCtrl[[2]][225]},
 "lions with control, start and lowest value" -> {sCtrl[[2]][0], Min[sCtrl[[2]] /@ Range[0, 225, 0.05]]}}


(* ::Text:: *)
(*Every drought here removes 40% of the carrying capacity, and the hyena cut lowers h from 2.2 to 1.5 only while the drought lasts. At h = 2.2 a 40% drought survives if it lasts 19 years but tips the herds if it lasts 47. Cutting hyena pressure to 1.5 only for the length of the drought keeps the herds on the healthy branch. The lions dip but stay well above the quasi-extinction level, and the full community returns afterwards. Temporary, drought-triggered hyena control protects the system at far lower cost than permanent control.*)


(* ::Section:: *)
(*7. Cross-check with the hand-written RKF45*)


(* ::Text:: *)
(*The seasonal model has an explicitly time-dependent right-hand side, a case the earlier checks did not cover. Here \[Epsilon] = 0.3 and the period is ten years.*)


P10 = 10. rYear;
rk = rkf45[Function[{t, u}, {u[[1]] (1 - u[[1]]/(k0 (1 + 0.3 Sin[2 Pi t/P10]))) - u[[1]] u[[2]]/(1 + u[[1]]),
     u[[2]] (bN u[[1]]/(1 + u[[1]]) - dN)}], {zStar, lStar[0, k0]}, {0, 200}, 1.*^-10];
sRef = forced[0.3, P10, 200];
"max |RKF45 - NDSolve| on [0, 200]" -> Max[Norm /@ (rk["u"] - Transpose[{sRef[[1]] /@ rk["t"], sRef[[2]] /@ rk["t"]}])]


(* ::Section:: *)
(*8. Interactive exploration*)


Manipulate[
 Module[{s = run[h, hd, delta, dur]},
  Plot[{s[[1]][t], s[[2]][t]}, {t, 0, 20 + dur + 100}, PlotStyle -> {cZebra, cLion}, PlotRange -> {0, 9},
   FrameLabel -> {"\[Tau]", "density"}, PlotLegends -> {"herds", "lions"}]],
 {{h, 2.2, "hyena pressure h"}, 0, 2.6}, {{hd, 2.2, "h during drought"}, 0, 2.6},
 {{delta, 0.4, "drought depth \[Delta]"}, 0, 0.8}, {{dur, 3., "drought length (tau)"}, 0.1, 15},
 ContinuousAction -> False]


(* ::Section:: *)
(*9. Export and conclusions*)


exportFig["fig05_resonance", figRes];
exportFig["fig05_hup_seasons", figHup];
exportFig["fig05_drought_h15", figMapA];
exportFig["fig05_drought_h22", figMapB];
exportFig["fig05_drought_control", figControl];


(* ::Item:: *)
(*Annual seasons are far too fast for the herd-lion system to follow. They act through their average, lowering the effective carrying capacity to k0 \[Sqrt](1 - \[Epsilon]^2).*)


(* ::Item:: *)
(*Seasonality therefore lowers the safe hyena pressure, for the herds and even more for the lions, so strongly seasonal savannas need a larger safety margin.*)


(* ::Item:: *)
(*Droughts tip the system only if they are both deep and long. The hyena pressure sets how much drought the Pride Lands can absorb.*)


(* ::Item:: *)
(*Temporary hyena control during droughts prevents collapse, a cheap intervention that a monitoring programme could trigger.*)
