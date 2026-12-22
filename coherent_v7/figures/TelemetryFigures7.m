(* Mathematica 9 / Wolfram Language. All figure layout, marks, curves and PDF
   drawing operations live in this file. No Python plotting or front end needed.
   Change sizes, colors or line widths here and evaluate the launcher again. *)
BeginPackage["TelemetryFigures7`"];
Figure7::usage = "Figure7[i] displays journal figure i, 1 to 3.";
ExportFigures7::usage = "ExportFigures7[] writes the three vector PDFs to figures/output. ExportFigures7[dir] uses a different destination.";
SetDataDirectory7::usage = "SetDataDirectory7[dir] selects a folder of regenerated CSV tables.";
Begin["`Private`"];
root7=DirectoryName[$InputFileName]; data7=FileNameJoin[{DirectoryName[root7],"reference"}];
SetDataDirectory7[d_String]:=If[FileExistsQ[FileNameJoin[{d,"thresholds.csv"}]],data7=d,$Failed];
names7={"fig1_telemetry_patterns","fig2_working_alphabets","fig3_field_thresholds"};
col={{1,1,1},{.12,.16,.19},{.73,.77,.79},{.04,.32,.50},{.74,.26,.06},
 {.91,.93,.94},{.58,.79,.92},{.97,.73,.48},{.26,.49,.38},{.47,.30,.56}};
join[x_,sep_]:=StringJoin[Riffle[x,sep]];
num[x_?NumberQ]:=x;
num[x_String]:=If[StringMatchQ[x,RegularExpression["[-+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?"]],
  ToExpression[StringReplace[x,RegularExpression["[eE]"]->"*^"]],x];
rd[n_]:=Map[num,Rest[Import[FileNameJoin[{data7,n<>".csv"}],"CSV"]],{2}];
(* Instructions: segment or polyline, filled rectangle, and anchored text.
   Coordinates are printer's points. Paths have no device-dependent markers. *)
ln[pts_,c_:2,w_:.85,d_:0]:={"l",pts,c,w,d};
bx[x_,y_,w_,h_,c_]:={"r",x,y,w,h,c};
tx[x_,y_,s_,z_,a_:0,bd_:0]:={"t",x,y,s,z,a,bd};
tickstr[v_]:=If[IntegerQ[v],ToString[v],ToString[N[v],InputForm]];
trim[v_]:=StringReplace[tickstr[v],RegularExpression["\\.0$|\\.$"]->""];
axes[x_,y_,w_,h_,xl_,yl_,xt_,yt_,xlab_,ylab_]:=Module[{X,Y},
 X[v_]:=x+w (v-xl[[1]])/(xl[[2]]-xl[[1]]);
 Y[v_]:=y+h (v-yl[[1]])/(yl[[2]]-yl[[1]]);
 Join[Table[ln[{{x,Y[v[[1]]]},{x+w,Y[v[[1]]]}},3,.34],{v,yt}],
 {ln[{{x,y+h},{x,y},{x+w,y}},2,.75],tx[x,y+h+6,8.3,ylab],tx[x+w/2,y-23,8.3,xlab,1]},
 Flatten[Table[{ln[{{X[v[[1]]],y},{X[v[[1]]],y-2.4}},2,.65],tx[X[v[[1]]],y-12,7.5,v[[2]],1]},{v,xt}],1],
 Flatten[Table[{ln[{{x-2.4,Y[v[[1]]]},{x,Y[v[[1]]]}},2,.65],tx[x-4,Y[v[[1]]]-2.5,7.5,v[[2]],2]},{v,yt}],1]]];
xy[data_,x_,y_,w_,h_,xl_,yl_]:=({x+w(#[[1]]-xl[[1]])/(xl[[2]]-xl[[1]]),y+h(#[[2]]-yl[[1]])/(yl[[2]]-yl[[1]])}& /@ data);
swatch[x_,y_,c_,d_,lab_]:={ln[{{x,y},{x+13,y}},c,1.4,d],tx[x+16,y-2.5,8,lab]};
fig1[]:=Module[{a=rd["patterns"],ang,arc,g,rect,xypts,part,pts,v,scale},
 ang=Table[2 Pi j/48,{j,0,48}];arc=({65+37 Cos[#],91+37 Sin[#]}& /@ ang);
 g={tx[10,170,9,"(a) Internally fed aperture",0,1],ln[arc,3,.9],
 ln[{{18,91},{113,91}},3,.4],ln[{{65,44},{65,137}},3,.4],
 bx[62.3,88.3,5.4,5.4,5],tx[70,81,7.4,"feed"],tx[110,92,7,"x"],tx[68,134,7,"y"],
 tx[65,39,8,"radius = 0.62 wavelengths",1],
 tx[102,99,7.6,"1"],tx[56,132,7.6,"2"],tx[21,100,7.6,"3"],tx[70,52,7.6,"4"]};
 g=Join[g,Table[With[{t=Pi j/2},bx[62.7+37 Cos[t],88.7+37 Sin[t],4.6,4.6,4]],{j,0,3}]];
 Do[v=If[m==1,159,331];part=Select[a,#[[1]]==m&];part=part[[Range[1,Length[part],3]]];
 g=Join[g,{tx[v-15,170,9,If[m==1,"(b) Sector centered at 0 degrees","(c) Sector centered at 90 degrees"],0,1]},
 axes[v,48,137,86,{-180,180},{0,1.1},{{-180,"-180"},{0,"0"},{180,"180"}},{{0,"0"},{.5,"0.5"},{1,"1"}},"Azimuth (degrees)","Relative radiated power"],
 {ln[xy[part[[All,{2,3}]],v,48,137,86,{-180,180},{0,1.1}],4,1.4],
 ln[xy[part[[All,{2,4}]],v,48,137,86,{-180,180},{0,1.1}],5,1.3,1]}],{m,1,2}];
 {485,185,Join[g,swatch[160,11,4,0,"Separate target"],swatch[273,11,5,1,"Shared binary witness"]]}];
fig2[]:=Module[{r=rd["alphabet_runs"],g={},rows,x,y=49,w=164,h=100,tau,k,j,colors={6,7,8,9},xx,yy},
 Do[x=If[j==1,43,284];tau=If[j==1,.10,.16];
 rows=Select[r,Abs[#[[1]]-tau]<.00001&];
 g=Join[g,{tx[x-8,177,9,If[j==1,"(a) Error tolerance = 0.10","(b) Error tolerance = 0.16"],0,1]},
 axes[x,y,w,h,{-1.915,-.685},{.135,1.365},{{-1.9,"-1.9"},{-1.3,"-1.3"},{-.7,"-0.7"}},{{.15,"0.15"},{.75,"0.75"},{1.35,"1.35"}},"Lower reactance","Upper reactance"],
 (bx[x+(#[[3]])w/41,y+#[[2]]h/41,(#[[4]]-#[[3]]+1)w/41+.04,h/41+.04,colors[[Round[#[[5]]]+1]]]& /@ rows),
 {ln[{{x,y},{x+w,y},{x+w,y+h},{x,y+h},{x,y}},2,.65]}],{j,2}];
 Do[x={40,133,235,343}[[k]];
 g=Join[g,{bx[x,8,10,7,colors[[k]]],ln[{{x,8},{x+10,8},{x+10,15},{x,15},{x,8}},2,.4],
 tx[x+14,8,8,{"Neither","Mode 1 only","Mode 2 only","Both modes"}[[k]]]}],{k,4}];{485,190,g}];
fig3[]:=Module[{p=rd["prediction"],th=rd["thresholds"],sl=rd["slopes"],g,pp,ss,j,s,v,xx,yy,c,si,pat,pts,lhs,rhs},
 lhs[a_]:=xy[a,44,51,167,93,{0,.12},{.21,.271}];rhs[a_]:=xy[a,283,51,167,93,{0,.90},{0,.20}];
 g=Join[{tx[15,180,9,"(a) Small-gap prediction",0,1],tx[255,180,9,"(b) Global threshold, centered circle",0,1]},
 axes[44,51,167,93,{0,.12},{.21,.271},{{0,"0"},{.06,"0.06"},{.12,"0.12"}},{{.22,"0.22"},{.24,"0.24"},{.26,"0.26"}},"Reactance gap g","Threshold / g"],
 axes[283,51,167,93,{0,.90},{0,.20},{{0,"0"},{.3,"0.3"},{.6,"0.6"},{.9,"0.9"}},{{0,"0"},{.1,"0.10"},{.2,"0.20"}},"Reactance gap g","Pattern-error tolerance"]];
 Do[s={{"ring",0,4},{"ring",.08,5},{"ellipse",.04,10}}[[j]];c=s[[3]];
 pp=SortBy[Select[p,#[[1]]==s[[1]]&&Abs[#[[2]]-s[[2]]]<.0001&&#[[3]]<=.120001&],#[[3]]&];
 ss=First[Select[sl,#[[1]]==s[[1]]&&Abs[#[[2]]-s[[2]]]<.0001&]][[3]];
 g=Join[g,{ln[lhs[{{0,ss},{.12,ss}}],c,.65,1]}];
 Do[pts=lhs[{{v[[3]],v[[6]]/v[[3]]},{v[[3]],v[[7]]/v[[3]]}}];
 g=Join[g,{ln[pts,c,1.0],ln[{pts[[1]]- {2,0},pts[[1]]+{2,0}},c,.7],
 ln[{pts[[2]]-{2,0},pts[[2]]+{2,0}},c,.7]}],{v,pp}],{j,3}];
 pp=SortBy[Select[th,#[[1]]=="ring"&&#[[5]]==0&&MemberQ[{0,30,60,90},Round[100 #[[6]]]]&],#[[6]]&];
 Do[c=If[j==1,4,5];pts=rhs[({#[[6]],If[j==1,(#[[7]]+#[[8]])/2,If[#[[6]]==0,0,#[[13]]]]}& /@ pp)];
 g=Join[g,{ln[pts,c,1.25,If[j==1,0,1]]},(bx[#[[1]]-1.6,#[[2]]-1.6,3.2,3.2,c]& /@ pts)],{j,2}];
 {485,193,Join[g,swatch[13,12,4,0,"Circle d=0"],swatch[77,12,5,0,"Circle d=.08"],swatch[152,12,10,0,"Ellipse d=.04"],
 swatch[272,12,4,0,"Global threshold"],swatch[372,12,5,1,"Packing bound"]]}];
(* Native editable Mathematica graphics, from exactly the same drawing marks.
   Text in the PDF renderer uses the standard PDF Helvetica faces. *)
rgb[c_]:=Apply[RGBColor,col[[c]]]; instructions[i_]:=Switch[i,1,fig1[],2,fig2[],3,fig3[]];
prim[{"l",p_,c_,w_,d_}]:={rgb[c],AbsoluteThickness[w],If[d==1,AbsoluteDashing[{4,2.5}],AbsoluteDashing[{}]],Line[p]};
prim[{"r",x_,y_,w_,h_,c_}]:={rgb[c],Rectangle[{x,y},{x+w,y+h}]};
prim[{"t",x_,y_,z_,s_,a_,b_}]:={rgb[2],Text[Style[s,FontFamily->"Helvetica",FontSize->z,FontWeight->If[b==1,"Bold","Plain"]],{x,y+.33 z},{{-1,0,1}[[a+1]],0}]};
Figure7[i_Integer]:=Block[{$IterationLimit=1000000},Module[{k=instructions[i]},Graphics[prim /@ k[[3]],PlotRange->{{0,k[[1]]},{0,k[[2]]}},PlotRangePadding->0,ImagePadding->0,ImageSize->k[[1]],AspectRatio->N[k[[2]]/k[[1]]]]]];
(* An ASCII vector PDF writer avoids front-end/raster export differences across
   old Mathematica installations. PDF xref offsets are byte counts, not estimates. *)
fmt[x_]:=Module[{v=Round[1000 Abs[N[x]]]},If[x<0,"-",""]<>IntegerString[Quotient[v,1000]]<>"."<>IntegerString[Mod[v,1000],10,3]];
colS[c_]:=colS[c]=join[fmt /@ col[[c]]," "]; coord[p_]:=join[fmt /@ p," "];
width[s_]:=Total[(Which[MemberQ[Characters[" .,:;!ilI'"],#],.255,MemberQ[Characters["mMwW"],#],.83,MemberQ[Characters["ftjr()"],#],.36,True,.55]& /@ Characters[s])];
esc[s_]:=StringReplace[s,{"\\"->"\\\\","("->"\\(",")"->"\\)"}];
pdfp[{"l",p_,c_,w_,d_}]:=join[{colS[c],"RG",fmt[w],"w",If[d==1,"[4 2.5] 0 d","[] 0 d"],coord[First[p]],"m",join[(coord[#]<>" l"& /@ Rest[p])," "],"S"}," "];
pdfp[{"r",x_,y_,w_,h_,c_}]:=colS[c]<>" rg "<>join[fmt /@ {x,y,w,h}," "]<>" re f";
pdfp[{"t",x_,y_,z_,s_,a_,b_}]:=colS[2]<>" rg BT /F"<>If[b==1,"2","1"]<>" "<>fmt[z]<>" Tf 1 0 0 1 "<>fmt[x-a z width[s]/2]<>" "<>fmt[y]<>" Tm ("<>esc[s]<>") Tj ET";
writePDF[file_,k_]:=Module[{stream,objs,out,off={},xref,n,handle},
 stream=join[pdfp /@ k[[3]],"\n"]<>"\n";
 objs={"<< /Type /Catalog /Pages 2 0 R >>","<< /Type /Pages /Count 1 /Kids [3 0 R] >>",
 "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 "<>ToString[k[[1]]]<>" "<>ToString[k[[2]]]<>"] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>",
 "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>","<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>",
 "<< /Length "<>ToString[StringLength[stream]]<>" >>\nstream\n"<>stream<>"endstream"};
 out="%PDF-1.4\n";Do[AppendTo[off,StringLength[out]];out=out<>ToString[n]<>" 0 obj\n"<>objs[[n]]<>"\nendobj\n",{n,Length[objs]}];
 xref=StringLength[out];out=out<>"xref\n0 7\n0000000000 65535 f \n"<>join[(IntegerString[#,10,10]<>" 00000 n "& /@ off),"\n"]<>"\ntrailer\n<< /Size 7 /Root 1 0 R >>\nstartxref\n"<>ToString[xref]<>"\n%%EOF\n";
 handle=OpenWrite[file,BinaryFormat->True];If[handle===$Failed,Return[$Failed]];BinaryWrite[handle,ToCharacterCode[out],"Byte"];Close[handle];file];
ExportFigures7[]:=ExportFigures7[FileNameJoin[{root7,"output"}]];
ExportFigures7[d_String]:=Block[{$IterationLimit=1000000},Module[{paths,i},If[!DirectoryQ[d],CreateDirectory[d]];paths=Table[FileNameJoin[{d,names7[[i]]<>".pdf"}],{i,3}];
 Do[writePDF[paths[[i]],instructions[i]],{i,3}];paths]];
End[];EndPackage[];
