(* Mathematica 9. Regenerate the manuscript figure from the CSV only. *)
BeginPackage["StateCountFigures11`"]
Figure11::usage="Figure11[] displays the five-element binary exclusion cover.";
ExportFigure11::usage="ExportFigure11[] writes the vector PDF in figures/output. An optional argument is an existing destination folder.";
Figure11SelfTest::usage="Figure11SelfTest[] checks the number of leaves, boundaries, overlap and area of every chart.";
LossFigure11::usage="LossFigure11[] displays the two versus three state comparison.";
ExportFigures11::usage="ExportFigures11[] writes both figures into output, or supply a folder.";
Begin["`Private`"]
figdir=DirectoryName[$InputFileName];
dat=FileNameJoin[{DirectoryName[figdir],"reference10","fig1_certified_boxes.csv"}];
number[v_?NumberQ]:=v;
number[v_String]:=If[StringMatchQ[v,RegularExpression["[0-9]+(\\.[0-9]+)?"]],ToExpression[v],$Failed];
rows[]:=Module[{a,r},a=Import[dat,"CSV"];If[!ListQ[a]||Length[a]!=27,Return[$Failed]];
 r=({number[#[[1]]],number[#[[2]]],number[#[[3]]],number[#[[4]]],number[#[[5]]],number[#[[6]]],#[[7]]}& /@ Rest[a]);
 If[FreeQ[r,$Failed],r,$Failed]];
Figure11SelfTest[]:=Module[{r=rows[],a,b,groups,d,ok,i,j},If[r===$Failed,Return[False]];
 ok=(Count[r[[All,7]],"C"]==16&&Count[r[[All,7]],"D"]==10);
 groups=Flatten[Table[{{i,j}},{i,0,2},{j,i,2}],2];
 Do[a=Select[r,#[[1]]==d[[1]]&&#[[2]]==d[[2]]&];
 ok=ok&&Length[a]>0&&And@@((#[[1]]<=#[[3]]<#[[4]]<=#[[1]]+1&&#[[2]]<=#[[5]]<#[[6]]<=#[[2]]+1)&/@a);
 ok=ok&&Abs[Total[((#[[4]]-#[[3]])(#[[6]]-#[[5]]))&/@a]-1]<10^-12;
 Do[b={a[[i]],a[[j]]};ok=ok&&(Min[b[[All,4]]]<=Max[b[[All,3]]]||Min[b[[All,6]]]<=Max[b[[All,5]]]),{i,Length[a]},{j,i+1,Length[a]}],{d,groups}];TrueQ[ok&&LossTest[]]];
(* Style controls. The notebook and the released PDF use exactly the same marks. *)
col={{1,1,1},{.12,.14,.16},{.35,.39,.43},{.67,.83,.89},{.94,.72,.44},{.02,.33,.48},{.78,.28,.05},{.83,.85,.87}};
join[x_,sep_]:=If[Length[x]==1,First[x],StringJoin[Riffle[x,sep]]];
rgb[c_]:=Apply[RGBColor,col[[c]]];
Get[FileNameJoin[{figdir,"VectorBackend.m"}]];
scene[]:=Module[{r=rows[],p={},x,y,dx,dy,c,i,lx=53,ly=57,s=62,ticks},
 ticks={"-infinity","-100","+100","+infinity"};
 Do[x=lx+s v[[3]];y=ly+s v[[5]];dx=s(v[[4]]-v[[3]]);dy=s(v[[6]]-v[[5]]);
 c=If[v[[7]]=="C",4,5];AppendTo[p,{"r",x,y,dx,dy,c}];
 AppendTo[p,{"l",{{x,y},{x+dx,y},{x+dx,y+dy},{x,y+dy},{x,y}},3,.4,0}];
 If[c==5,AppendTo[p,{"l",{{x+.30 dx,y+.30 dy},{x+.70 dx,y+.70 dy}},3,.7,0}]],{v,r}];
 Do[AppendTo[p,{"t",lx+s i,43,9,ticks[[i+1]],1,0}];
 AppendTo[p,{"t",lx-5,ly+s i-3,9,ticks[[i+1]],2,0}],{i,0,3}];
 p=Join[p,{{"t",146,255,10.5,"Vertical: second reactance (ohms)",1,1},
 {"t",146,28,10.5,"First reactance (ohms)",1,1},
 {"t",183,103,8.5,"Exchange",1,0},{"t",183,92,8.5,"state labels",1,0},
 {"r",49,5,11,8,4},{"t",65,5.2,9,"C excluded",0,0},
 {"r",155,5,11,8,5},{"l",{{158,7},{163,11}},3,.7,0},{"t",171,5.2,9,"D excluded",0,0}}];{267,270,p}];
Figure11[]:=Block[{$IterationLimit=1000000},Module[{k=scene[]},
 Graphics[prim/@k[[3]],PlotRange->{{0,k[[1]]},{0,k[[2]]}},PlotRangePadding->0,ImagePadding->0,AspectRatio->N[k[[2]]/k[[1]]],ImageSize->360]]];
ExportFigure11[d_:Automatic]:=Block[{$IterationLimit=1000000},Module[{dest},dest=If[d===Automatic,FileNameJoin[{figdir,"output"}],d];
 If[!Figure11SelfTest[],Print["Figure data failed the chart-area/overlap checks."];Return[$Failed]];
 If[!DirectoryQ[dest],CreateDirectory[dest]];writePDF[FileNameJoin[{dest,"fig1_binary_cover.pdf"}],scene[]]]];
(* Fig. 2: per-task binary loss enclosure and ternary upper bound. *)
lossData[]:=Module[{a=Import[FileNameJoin[{DirectoryName[figdir],"reference11","fig2_loss_bounds.csv"}],"CSV"]},
 If[!ListQ[a]||Length[a]!=5,Return[$Failed]];
 ({#[[1]],#[[2]],number[#[[3]]],number[#[[4]]],number[#[[5]]]}& /@ Rest[a])];
LossTest[]:=Module[{r=lossData[]},If[r===$Failed||!FreeQ[r,$Failed],Return[False]];
 TrueQ[r[[All,1]]=={"EF","EF","GH","GH"}&&r[[All,2]]=={"accepted","incident","accepted","incident"}&&
 And@@((0.4<#[[5]]<1<#[[3]]<#[[4]]<2)&/@r)]];
lossScene[]:=Module[{r=lossData[],p={},i,y,l,u,v,x,labels},
 x[t_]:=73+150 (t-.6);
 labels={"E/F accepted","E/F incident","G/H accepted","G/H incident"};
 Do[AppendTo[p,{"l",{{x[i/10],43},{x[i/10],151}},If[i==10,2,8],If[i==10,.9,.45],If[i==10,1,0]}];
 AppendTo[p,{"t",x[i/10],30,9,If[Mod[i,10]==0,ToString[Quotient[i,10]]<>".0",ToString[Quotient[i,10]]<>"."<>ToString[Mod[i,10]]],1,0}],{i,6,20,2}];
 Do[y=140-28 (i-1);l=x[r[[i,3]]];u=x[r[[i,4]]];v=x[r[[i,5]]];
 AppendTo[p,{"t",65,y-3,9.2,labels[[i]],2,0}];
 AppendTo[p,{"l",{{l,y},{u,y}},6,2.6,0}];
 AppendTo[p,{"l",{{l,y-4},{l,y+4}},6,1.35,0}];
 AppendTo[p,{"l",{{u,y-4},{u,y+4}},6,1.35,0}];
 AppendTo[p,{"r",v-3,y-3,6,6,7}],{i,4}];
 p=Join[p,{{"l",{{73,43},{283,43}},3,.6,0},
 {"t",177,11,10,"Worst-mode loss (dB)",1,1},
 {"l",{{12,170},{29,170}},6,2.6,0},{"l",{{12,166},{12,174}},6,1.35,0},
 {"l",{{29,166},{29,174}},6,1.35,0},{"t",35,167,9.2,"Two states: bounds",0,0},
 {"r",143,167,6,6,7},{"t",155,167,9.2,"Three states: upper bound",0,0}}];
 {296,183,p}];
LossFigure11[]:=Block[{$IterationLimit=1000000},Module[{k=lossScene[]},
 Graphics[prim/@k[[3]],PlotRange->{{0,k[[1]]},{0,k[[2]]}},PlotRangePadding->0,ImagePadding->0,AspectRatio->N[k[[2]]/k[[1]]],ImageSize->490]]];
ExportFigures11[d_:Automatic]:=Block[{$IterationLimit=1000000},Module[{dest},
 If[!Figure11SelfTest[],Return[$Failed]];
 dest=If[d===Automatic,FileNameJoin[{figdir,"output"}],d];
 {ExportFigure11[dest],writePDF[FileNameJoin[{dest,"fig2_loss_bounds.pdf"}],lossScene[]]}]];
End[]
EndPackage[]

