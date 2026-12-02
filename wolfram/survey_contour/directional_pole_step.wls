(* 30 s. Single-direction derivative of the native return; a projected zero has a transverse residual. *)
$HistoryLength = 0;
a = {{1+z,z},{0,2-z}}; b = {{1,z},{z,2}};
c = {{z,1},{1,-z}}; d = {{1+z^2,1},{2,z^2}};
v = {1,I};
y = Inverse[a].b.v;
dy = Inverse[a].(D[b,z].v-D[a,z].y);
r = d.v+c.y;
dr = D[d,z].v+D[c,z].y+c.dy;
zero[vv_] := AllTrue[Flatten[{vv}], (Together[#]===0)&];
transverse = {{z,0},{1,1}}.{1,0};
checks = {zero[a.y-b.v], zero[dy-D[y,z]], zero[dr-D[r,z]],
  !zero[dr-(D[d,z].v+D[c,z].y)],
  (({1,0}.transverse)/.z->0)===0, (transverse/.z->0)==={0,1}};
ClearSystemCache[];
If[And @@ checks, Print["PASS directional_pole_step"]; Exit[0],
  Print["FAIL directional_pole_step ",checks]; Exit[1]];
