BeginPackage["JkoptFlight`"];

FlightStep::usage = "FlightStep[{x,y,v,heading}, {thrust,turnRate}, dt, drag] advances one planar point mass.";
FlightEstimate::usage = "FlightEstimate[previous, position, dt] estimates speed and heading from consecutive positions.";
FlightShift::usage = "FlightShift[controls] drops the first interval and repeats the last one.";
FlightAssignment::usage = "FlightAssignment[initial, scenarios, weights] returns the assignment LP as {objective, constraints}.";
FlightProgram::usage = "FlightProgram[initial, controls, scenarios, roles, z, config, links, discs] returns {objective, constraints} for a fixed role permutation.";

Begin["`Private`"];

FlightStep[{x_, y_, v_, heading_}, {thrust_, turnRate_}, dt_, drag_] :=
  With[{speed = v + dt (thrust - drag v^2), angle = heading + dt turnRate},
    {x + dt speed Cos[angle], y + dt speed Sin[angle], speed, angle}
  ];

FlightEstimate[{x_, y_, _, heading_}, {u_, v_}, dt_] :=
  With[{dx = u - x, dy = v - y},
    If[TrueQ[dt <= 0], $Failed,
       {u, v, Sqrt[dx^2 + dy^2]/dt, If[dx == 0 && dy == 0, heading, ArcTan[dx, dy]]}]
  ];

FlightShift[controls_List] :=
  If[MatchQ[Dimensions[controls], {_Integer, _Integer, 2}],
     Append[Rest[controls], Last[controls]], $Failed];

squared[r_] := r.r;

FlightAssignment[initial_, scenarios_, weights_] := Module[
  {n = Length[initial], costs, margins},
  If[n == 0 || Dimensions[initial] =!= {n, 4} || Dimensions[weights] =!= {n, n} ||
     !MatchQ[Dimensions[scenarios], {_Integer, _Integer, n, 2}], Return[$Failed]];
  costs = Table[
    Max[Table[squared[initial[[i, 1 ;; 2]] - path[[1, j]]], {path, scenarios}]],
    {i, n}, {j, n}];
  margins = Join[weights, Transpose[weights]];
  {Total[Flatten[costs weights]],
   And @@ Join[(Total[#] == 1 & /@ margins), (# >= 0 & /@ Flatten[weights])]}
];

(* These are the Bernstein coefficients of squared distance along a segment. *)
clear[a_, b_, radius_] := a.a >= radius^2 && a.b >= radius^2 && b.b >= radius^2;

FlightProgram[initial_, controls_, scenarios_, roles_, z_, config_, links_, discs_] :=
 Module[{n = Length[initial], h = Length[controls], step, states, p, loss, bounds,
         clearance, obstacles, ranges, epigraph},
  If[n == 0 || h == 0 || Dimensions[initial] =!= {n, 4} || Sort[roles] =!= Range[n] ||
     Dimensions[controls] =!= {h, n, 2} ||
     !AllTrue[links, MatchQ[#, {_Integer, _Integer, _}] &&
              1 <= #[[1]] <= n && 1 <= #[[2]] <= n && #[[1]] != #[[2]] &] ||
     !AllTrue[discs, MatchQ[#, {{_, _}, _}] &] ||
     Dimensions[scenarios] =!= {Length[scenarios], h, n, 2}, Return[$Failed]];
  step[agents_, inputs_] := MapThread[
    FlightStep[#1, #2, config["dt"], config["drag"]] &, {agents, inputs}];
  states = FoldList[step, initial, controls];
  p[t_, i_] := states[[t + 1, i, 1 ;; 2]];
  loss[path_] := Total[Flatten[Table[
    squared[p[t, i] - path[[t, roles[[i]]]]], {t, h}, {i, n}]]];
  epigraph = Table[z >= loss[path], {path, scenarios}];
  bounds = {
    Table[0 <= states[[t + 1, i, 3]] <= config["maxSpeed"], {t, 0, h}, {i, n}],
    Table[0 <= controls[[t, i, 1]] <= config["maxThrust"] &&
          Abs[controls[[t, i, 2]]] <= config["maxTurn"], {t, h}, {i, n}]};
  clearance = If[TrueQ[config["separation"] == 0], {}, Table[
    clear[p[t - 1, i] - p[t - 1, j], p[t, i] - p[t, j], config["separation"]],
    {t, h}, {i, n}, {j, i - 1}]];
  obstacles = Table[
    clear[p[t - 1, i] - disc[[1]], p[t, i] - disc[[1]], disc[[2]]],
    {t, h}, {i, n}, {disc, discs}];
  ranges = Table[
    squared[p[t, link[[1]]] - p[t, link[[2]]]] <= link[[3]]^2,
    {t, 0, h}, {link, links}];
  {z + config["effort"] Total[Flatten[controls]^2],
   And @@ Flatten[{bounds, clearance, obstacles, ranges, epigraph}]}
];

End[];
EndPackage[];
