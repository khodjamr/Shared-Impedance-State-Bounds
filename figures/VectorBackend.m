(* Internal graphics and vector PDF primitives, shared with the version-7 renderer. *)
prim[{"l",p_,c_,w_,d_}]:={rgb[c],AbsoluteThickness[w],If[d==1,AbsoluteDashing[{4,2.5}],AbsoluteDashing[{}]],Line[p]};
prim[{"r",x_,y_,w_,h_,c_}]:={rgb[c],Rectangle[{x,y},{x+w,y+h}]};
prim[{"t",x_,y_,z_,s_,a_,b_}]:={rgb[2],Text[Style[s,FontFamily->"Helvetica",FontSize->z,FontWeight->If[b==1,"Bold","Plain"]],{x,y+.33 z},{{-1,0,1}[[a+1]],0}]};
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

