(* ::Package:: *)

(* solvers.wl : the hand-written integrators built and tested in 00_Solvers.nb.
   f is a function f[t, u] returning du/dt as a list, u0 a list of initial values, dt the step size. *)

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

(* Runge-Kutta-Fehlberg 4(5) with adaptive step size (Fehlberg 1969).
   The embedded 5th-order solution estimates the local error of the 4th-order step;
   the step is accepted when the mixed absolute/relative error is below tol. *)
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
       err = Max[Abs[u5 - u4]/(1 + Abs[u])];
       If[err <= tol, t += dt; u = u4; Sow[{t, u}]];
       dt = dt Min[4., Max[0.1, 0.84 (tol/(err + 1.*^-300))^(1/4)]]]];
   data = First[data];
   <|"t" -> data[[All, 1]], "u" -> data[[All, 2]], "evaluations" -> nEval,
     "steps" -> Length[data] - 1|>];
