file = FileNameJoin[{Environment["APPENDIXA_RUNTIME"], "packages", "PackageX", "X", "Kernel", "init.m"}];
Get[file];
args = Rest[$ScriptCommandLine];
exactIntegralQ[value_] := value =!= $Failed &&
    FreeQ[value, _Real|_LoopIntegrate|_LoopRefine|_PVA|_PVB|_PVC|_PVD|Indeterminate|ComplexInfinity];
If[args === {"probe"},
  value = Check[LoopRefine[LoopIntegrate[1,q,{q,mh,1}], Analytic -> True], $Failed];
  If[!exactIntegralQ[value], Print["Package-X interface failure"]; Exit[1]];
  Print["Mathematica ",$Version];
  Print["Bundled Package-X: ",file];
  Print["Package-X interface PASS"];
  Exit[0]
];
If[Length[args] =!= 2, Print["Expected probe or input and output paths"]; Exit[1]];
requests = Check[Import[args[[1]], "RawJSON"], $Failed];
If[!ListQ[requests], Print["Invalid Package-X requests"]; Exit[1]];
invariants = {LDot[P,P] -> PP, LDot[P,R] -> PR, LDot[R,R] -> R2Sq};
results = Table[
  weights = req["weights"];
  families = If[req["kind"] == "hard", {{q,mh},{q,0}}, {{q,ml},{q+P,ml},{q+R,ml}}];
  props = Select[MapThread[Append, {families, weights}], Last[#] > 0 &];
  numerator = LDot[q,q]^req["q2"] LDot[q,P]^req["qp"] LDot[q,R]^req["qr"];
  pv = Apply[LoopIntegrate, Join[{numerator,q},props]];
  value = Check[LoopRefine[If[Length[families] == 3 && Last[weights] != 0,
                             pv /. invariants, pv], Analytic -> True] /. invariants, $Failed];
  If[!exactIntegralQ[value],
     Print["PACKAGE_X_FAILURE ",req]; Exit[1]];
  Print["PACKAGE_X_DONE ",req["key"]];
  <|"key" -> req["key"], "result" -> ToString[value,InputForm]|>,
  {req,requests}];
If[Check[Export[args[[2]],results,"RawJSON"], $Failed] === $Failed, Exit[1]];
