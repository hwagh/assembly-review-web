(function(root){
'use strict';
const E={};

/* ================= STEP product tree (recovers nested groups that the mesh reader flattens) ================= */
function splitArgs(s){
  const out=[];let d=0,q=false,cur='';
  for(let i=0;i<s.length;i++){const c=s[i];
    if(c==="'"){q=!q;cur+=c;continue;}
    if(!q){ if(c==='(')d++; else if(c===')')d--; else if(c===','&&d===0){out.push(cur.trim());cur='';continue;} }
    cur+=c;}
  out.push(cur.trim());return out;
}
const unq=s=>(s||'').replace(/^'|'$/g,'').replace(/''/g,"'").trim();
E.parseStepTree=function(text){
  const re=/#(\d+)\s*=\s*(PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE|PRODUCT_DEFINITION_FORMATION|PRODUCT_DEFINITION|PRODUCT|NEXT_ASSEMBLY_USAGE_OCCURRENCE)\s*\(([^;]*?)\)\s*;/g;
  const prod={},form={},pd={},edges=[];let m;
  while((m=re.exec(text))){
    const a=splitArgs(m[3]);
    if(m[2]==='PRODUCT') prod[m[1]]=unq(a[1])||unq(a[0]);
    else if(m[2].startsWith('PRODUCT_DEFINITION_FORMATION')) form[m[1]]=(a[2]||'').replace('#','');
    else if(m[2]==='PRODUCT_DEFINITION') pd[m[1]]=(a[2]||'').replace('#','');
    else edges.push([(a[3]||'').replace('#',''),(a[4]||'').replace('#','')]);
  }
  if(!edges.length) return null;
  const kids={},isChild=new Set();
  edges.forEach(([p,c])=>{(kids[p]=kids[p]||[]).push(c);isChild.add(c);});
  const nameOf=id=>prod[form[pd[id]]]||('part '+id);
  const build=(id,depth)=>({name:nameOf(id),kids:depth>40?[]:(kids[id]||[]).map(c=>build(c,depth+1))});
  const roots=Object.keys(kids).filter(p=>!isChild.has(p)).map(p=>build(p,0));
  if(!roots.length) return null;
  const count=n=>1+n.kids.reduce((s,k)=>s+count(k),0);
  roots.sort((a,b)=>count(b)-count(a));
  return roots[0];
};
function leavesWithPath(n,path,out){
  if(!n.kids.length){out.push({name:n.name,path:path.slice()});return;}
  n.kids.forEach(k=>leavesWithPath(k,path.concat([n.name]),out));
}
function libraryPaths(node,path,map){
  const p=node.name?path.concat([node.name]):path;
  (node.meshes||[]).forEach(i=>map[i]=p.length?p:['Assembly']);
  (node.children||[]).forEach(c=>libraryPaths(c,p,map));
}

/* ================= small vector helpers ================= */
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]],mul=(a,s)=>[a[0]*s,a[1]*s,a[2]*s];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const len=a=>Math.sqrt(dot(a,a)),nrm=a=>{const l=len(a)||1;return [a[0]/l,a[1]/l,a[2]/l];};

/* ================= BVH over triangles ================= */
function buildBVH(pos,idx){
  const nt=idx.length/3, cen=new Float32Array(nt*3), tb=new Float32Array(nt*6);
  for(let t=0;t<nt;t++){
    for(let k=0;k<3;k++){let lo=Infinity,hi=-Infinity;
      for(let v=0;v<3;v++){const x=pos[idx[t*3+v]*3+k];if(x<lo)lo=x;if(x>hi)hi=x;}
      tb[t*6+k]=lo;tb[t*6+3+k]=hi;cen[t*3+k]=(lo+hi)/2;}
  }
  const order=new Int32Array(nt);for(let i=0;i<nt;i++)order[i]=i;
  const box=[],L=[],R=[],S=[],C=[];
  (function rec(s,e){
    const id=box.length;box.push(null);L.push(-1);R.push(-1);S.push(s);C.push(e-s);
    const b=[Infinity,Infinity,Infinity,-Infinity,-Infinity,-Infinity];
    for(let i=s;i<e;i++){const t=order[i];for(let k=0;k<3;k++){if(tb[t*6+k]<b[k])b[k]=tb[t*6+k];if(tb[t*6+3+k]>b[k+3])b[k+3]=tb[t*6+3+k];}}
    box[id]=b;
    if(e-s<=8) return id;
    let ax=0,ext=b[3]-b[0];for(let k=1;k<3;k++)if(b[k+3]-b[k]>ext){ext=b[k+3]-b[k];ax=k;}
    const sl=Array.prototype.slice.call(order,s,e).sort((p,q)=>cen[p*3+ax]-cen[q*3+ax]);
    for(let i=0;i<sl.length;i++)order[s+i]=sl[i];
    const mid=(s+e)>>1; L[id]=rec(s,mid);R[id]=rec(mid,e);C[id]=0;return id;
  })(0,nt);
  return {box,L,R,S,C,order,tb};
}
function boxDist2(a,b){let d=0;for(let k=0;k<3;k++){const g=Math.max(a[k]-b[k+3],b[k]-a[k+3],0);d+=g*g;}return d;}
function ptBox2(p,b){let d=0;for(let k=0;k<3;k++){const g=Math.max(b[k]-p[k],p[k]-b[k+3],0);d+=g*g;}return d;}

/* ================= triangle primitives ================= */
function ptTri2(p,a,b,c){ // Ericson closest point on triangle, squared distance
  const ab=sub(b,a),ac=sub(c,a),ap=sub(p,a),d1=dot(ab,ap),d2=dot(ac,ap);
  if(d1<=0&&d2<=0) return dot(ap,ap);
  const bp=sub(p,b),d3=dot(ab,bp),d4=dot(ac,bp);
  if(d3>=0&&d4<=d3){return dot(bp,bp);}
  const vc=d1*d4-d3*d2;
  if(vc<=0&&d1>=0&&d3<=0){const v=d1/(d1-d3),q=sub(ap,mul(ab,v));return dot(q,q);}
  const cp=sub(p,c),d5=dot(ab,cp),d6=dot(ac,cp);
  if(d6>=0&&d5<=d6) return dot(cp,cp);
  const vb=d5*d2-d1*d6;
  if(vb<=0&&d2>=0&&d6<=0){const w=d2/(d2-d6),q=sub(ap,mul(ac,w));return dot(q,q);}
  const va=d3*d6-d5*d4;
  if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0){const w=(d4-d3)/((d4-d3)+(d5-d6)),q=sub(bp,mul(sub(c,b),w));return dot(q,q);}
  const den=1/(va+vb+vc),v=vb*den,w=vc*den,q=sub(ap,add(mul(ab,v),mul(ac,w)));return dot(q,q);
}
function segSeg2(p1,q1,p2,q2){
  const d1=sub(q1,p1),d2=sub(q2,p2),r=sub(p1,p2),a=dot(d1,d1),e=dot(d2,d2),f=dot(d2,r);let s,t;
  if(a<=1e-12&&e<=1e-12){return dot(r,r);}
  if(a<=1e-12){s=0;t=Math.min(1,Math.max(0,f/e));}
  else{const c=dot(d1,r);
    if(e<=1e-12){t=0;s=Math.min(1,Math.max(0,-c/a));}
    else{const b=dot(d1,d2),den=a*e-b*b;
      s=den>1e-12?Math.min(1,Math.max(0,(b*f-c*e)/den)):0;
      t=(b*s+f)/e;
      if(t<0){t=0;s=Math.min(1,Math.max(0,-c/a));}else if(t>1){t=1;s=Math.min(1,Math.max(0,(b-c)/a));}}}
  const c1=add(p1,mul(d1,s)),c2=add(p2,mul(d2,t)),d=sub(c1,c2);return dot(d,d);
}
function triDist2(A,B){
  let m=Infinity;
  for(let i=0;i<3;i++){m=Math.min(m,ptTri2(A[i],B[0],B[1],B[2]),ptTri2(B[i],A[0],A[1],A[2]));}
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)m=Math.min(m,segSeg2(A[i],A[(i+1)%3],B[j],B[(j+1)%3]));
  return m;
}
const EPS_PLANE=0.004;
function triCross(A,B){ // proper crossing only (coplanar contact is not interference)
  const nB=cross(sub(B[1],B[0]),sub(B[2],B[0])),lB=len(nB);if(lB<1e-12)return null;const nb=mul(nB,1/lB);
  const dA=A.map(p=>dot(nb,sub(p,B[0])));
  if((dA[0]>EPS_PLANE&&dA[1]>EPS_PLANE&&dA[2]>EPS_PLANE)||(dA[0]<-EPS_PLANE&&dA[1]<-EPS_PLANE&&dA[2]<-EPS_PLANE))return null;
  if(Math.abs(dA[0])<=EPS_PLANE&&Math.abs(dA[1])<=EPS_PLANE&&Math.abs(dA[2])<=EPS_PLANE)return null;
  const nA=cross(sub(A[1],A[0]),sub(A[2],A[0])),lA=len(nA);if(lA<1e-12)return null;const na=mul(nA,1/lA);
  const dB=B.map(p=>dot(na,sub(p,A[0])));
  if((dB[0]>EPS_PLANE&&dB[1]>EPS_PLANE&&dB[2]>EPS_PLANE)||(dB[0]<-EPS_PLANE&&dB[1]<-EPS_PLANE&&dB[2]<-EPS_PLANE))return null;
  if(Math.abs(dB[0])<=EPS_PLANE&&Math.abs(dB[1])<=EPS_PLANE&&Math.abs(dB[2])<=EPS_PLANE)return null;
  const D=cross(na,nb);if(len(D)<1e-9)return null;const Dn=nrm(D);
  const interval=(T,d,n,P0)=>{ // interval of triangle T along line direction Dn
    const pts=[];
    for(let i=0;i<3;i++){const j=(i+1)%3;
      if((d[i]>0&&d[j]<0)||(d[i]<0&&d[j]>0)){const t=d[i]/(d[i]-d[j]);pts.push(dot(Dn,add(T[i],mul(sub(T[j],T[i]),t))));}
      else if(Math.abs(d[i])<=EPS_PLANE)pts.push(dot(Dn,T[i]));}
    if(pts.length<2)return null;return [Math.min(...pts),Math.max(...pts)];};
  const iA=interval(A,dA),iB=interval(B,dB);if(!iA||!iB)return null;
  const lo=Math.max(iA[0],iB[0]),hi=Math.min(iA[1],iB[1]);
  if(hi-lo<=1e-4)return null;
  return add(A[0],mul(sub(A[1],A[0]),0)); // location refined by caller
}

/* ================= part-vs-part query ================= */
function tri(P,t,out){const i=P.idx,p=P.pos;for(let v=0;v<3;v++){const k=i[t*3+v]*3;out[v]=[p[k],p[k+1],p[k+2]];}return out;}
function query(A,B,cut){
  let best=cut*cut,cross_=0,cpts=[],bA=null,bB=null;
  const st=[[0,0]],ta=[0,0,0],tb=[0,0,0];
  while(st.length){
    const [na,nb]=st.pop();
    if(boxDist2(A.bvh.box[na],B.bvh.box[nb])>best) continue;
    const la=A.bvh.L[na]<0,lb=B.bvh.L[nb]<0;
    if(la&&lb){
      for(let i=0;i<A.bvh.C[na];i++){const t1=A.bvh.order[A.bvh.S[na]+i];tri(A,t1,ta);
        for(let j=0;j<B.bvh.C[nb];j++){const t2=B.bvh.order[B.bvh.S[nb]+j];
          if(boxDist2(A.bvh.tb.subarray(t1*6,t1*6+6),B.bvh.tb.subarray(t2*6,t2*6+6))>best) continue;
          tri(B,t2,tb);
          if(triCross(ta,tb)){cross_++;if(cpts.length<60)cpts.push(mul(add(add(ta[0],ta[1]),ta[2]),1/3));best=0;bA=ta.map(x=>x.slice());bB=tb.map(x=>x.slice());continue;}
          const d=triDist2(ta,tb);
          if(d<best){best=d;bA=ta.map(x=>x.slice());bB=tb.map(x=>x.slice());}
        }}
    } else if(la){ st.push([na,B.bvh.L[nb]],[na,B.bvh.R[nb]]); }
    else if(lb){ st.push([A.bvh.L[na],nb],[A.bvh.R[na],nb]); }
    else if(boxVol(A.bvh.box[na])>=boxVol(B.bvh.box[nb])){ st.push([A.bvh.L[na],nb],[A.bvh.R[na],nb]); }
    else { st.push([na,B.bvh.L[nb]],[na,B.bvh.R[nb]]); }
  }
  const cen=t=>t?mul(add(add(t[0],t[1]),t[2]),1/3):null;
  return {dist:Math.sqrt(best),cross:cross_,cpts,ca:cen(bA),cb:cen(bB)};
}
const boxVol=b=>(b[3]-b[0]+1e-6)*(b[4]-b[1]+1e-6)*(b[5]-b[2]+1e-6);

function pointDist(P,p,cap){
  let best=cap*cap;const st=[0],t=[0,0,0];
  while(st.length){const n=st.pop();
    if(ptBox2(p,P.bvh.box[n])>best)continue;
    if(P.bvh.L[n]<0){for(let i=0;i<P.bvh.C[n];i++){tri(P,P.bvh.order[P.bvh.S[n]+i],t);const d=ptTri2(p,t[0],t[1],t[2]);if(d<best)best=d;}}
    else st.push(P.bvh.L[n],P.bvh.R[n]);}
  return Math.sqrt(best);
}
const RAY=nrm([1,0.3712,0.2193]);
function inside(P,p){ // ray parity
  let hits=0;const st=[0],t=[0,0,0];
  const inv=[1/RAY[0],1/RAY[1],1/RAY[2]];
  while(st.length){const n=st.pop(),b=P.bvh.box[n];
    let t0=0,t1=Infinity,ok=true;
    for(let k=0;k<3;k++){const a=(b[k]-p[k])*inv[k],c=(b[k+3]-p[k])*inv[k];t0=Math.max(t0,Math.min(a,c));t1=Math.min(t1,Math.max(a,c));if(t0>t1){ok=false;break;}}
    if(!ok)continue;
    if(P.bvh.L[n]<0){for(let i=0;i<P.bvh.C[n];i++){tri(P,P.bvh.order[P.bvh.S[n]+i],t);
      const e1=sub(t[1],t[0]),e2=sub(t[2],t[0]),h=cross(RAY,e2),a=dot(e1,h);if(Math.abs(a)<1e-12)continue;
      const f=1/a,s=sub(p,t[0]),u=f*dot(s,h);if(u<0||u>1)continue;const q=cross(s,e1),v=f*dot(RAY,q);if(v<0||u+v>1)continue;
      if(f*dot(e2,q)>1e-9)hits++;}}
    else st.push(P.bvh.L[n],P.bvh.R[n]);}
  return hits%2===1;
}
function depthInto(A,B){ // how far vertices of A sit inside B
  let best=0;const bb=B.bbox,pos=A.pos;
  for(let v=0;v<pos.length/3;v++){const p=[pos[v*3],pos[v*3+1],pos[v*3+2]];
    if(p[0]<bb[0]||p[1]<bb[1]||p[2]<bb[2]||p[0]>bb[3]||p[1]>bb[4]||p[2]>bb[5])continue;
    if(inside(B,p)){const d=pointDist(B,p,50);if(d>best)best=d;}}
  return best;
}

/* ================= cylinders from B-rep face ranges ================= */
function eig3(M){ // Jacobi for symmetric 3x3, returns [{val,vec}] sorted ascending
  const a=[M[0].slice(),M[1].slice(),M[2].slice()],v=[[1,0,0],[0,1,0],[0,0,1]];
  for(let it=0;it<30;it++){
    let p=0,q=1,m=Math.abs(a[0][1]);if(Math.abs(a[0][2])>m){p=0;q=2;m=Math.abs(a[0][2]);}if(Math.abs(a[1][2])>m){p=1;q=2;m=Math.abs(a[1][2]);}
    if(m<1e-14)break;
    const th=(a[q][q]-a[p][p])/(2*a[p][q]),t=Math.sign(th||1)/(Math.abs(th)+Math.sqrt(th*th+1)),c=1/Math.sqrt(t*t+1),s=t*c;
    for(let k=0;k<3;k++){const akp=a[k][p],akq=a[k][q];a[k][p]=c*akp-s*akq;a[k][q]=s*akp+c*akq;}
    for(let k=0;k<3;k++){const apk=a[p][k],aqk=a[q][k];a[p][k]=c*apk-s*aqk;a[q][k]=s*apk+c*aqk;}
    for(let k=0;k<3;k++){const vkp=v[k][p],vkq=v[k][q];v[k][p]=c*vkp-s*vkq;v[k][q]=s*vkp+c*vkq;}
  }
  return [0,1,2].map(i=>({val:a[i][i],vec:[v[0][i],v[1][i],v[2][i]]})).sort((x,y)=>x.val-y.val);
}
function cylindersOf(part){
  const out=[];const {pos,idx,nrmA,faces}=part;if(!faces||!nrmA)return out;
  for(const f of faces){
    const vs=new Set();for(let t=f.first;t<=f.last;t++)for(let k=0;k<3;k++)vs.add(idx[t*3+k]);
    if(vs.size<8)continue;
    const C=[[0,0,0],[0,0,0],[0,0,0]];
    vs.forEach(v=>{const n=[nrmA[v*3],nrmA[v*3+1],nrmA[v*3+2]];for(let i=0;i<3;i++)for(let j=0;j<3;j++)C[i][j]+=n[i]*n[j];});
    const tr=C[0][0]+C[1][1]+C[2][2];if(tr<=0)continue;
    const e=eig3(C);
    if(e[0].val/tr>0.004||e[1].val/tr<0.05)continue;
    let ax=nrm(e[0].vec);
    const ref=Math.abs(ax[0])>1e-6?ax[0]:Math.abs(ax[1])>1e-6?ax[1]:ax[2];if(ref<0)ax=mul(ax,-1);
    const u=nrm(cross(ax,Math.abs(ax[0])<0.9?[1,0,0]:[0,1,0])),w=cross(ax,u);
    const pts=[];let tmin=Infinity,tmax=-Infinity,tsum=0;
    vs.forEach(v=>{const p=[pos[v*3],pos[v*3+1],pos[v*3+2]],tt=dot(p,ax);pts.push([dot(p,u),dot(p,w)]);tsum+=tt;if(tt<tmin)tmin=tt;if(tt>tmax)tmax=tt;});
    // Kasa circle fit
    let sxx=0,sxy=0,syy=0,sx=0,sy=0,sz=0,sxz=0,syz=0;const n=pts.length;
    pts.forEach(([x,y])=>{const z=x*x+y*y;sxx+=x*x;sxy+=x*y;syy+=y*y;sx+=x;sy+=y;sz+=z;sxz+=x*z;syz+=y*z;});
    const M3=[[sxx,sxy,sx],[sxy,syy,sy],[sx,sy,n]],rhs=[sxz,syz,sz];
    const det=m=>m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
    const D=det(M3);if(Math.abs(D)<1e-9)continue;
    const rep=(col)=>{const m=M3.map((r,i)=>r.map((x,j)=>j===col?rhs[i]:x));return det(m)/D;};
    const A_=rep(0),B_=rep(1),C_=rep(2),cx=A_/2,cy=B_/2,r2=C_+cx*cx+cy*cy;if(r2<=0)continue;const r=Math.sqrt(r2);
    let ss=0;pts.forEach(([x,y])=>{const d=Math.hypot(x-cx,y-cy)-r;ss+=d*d;});
    if(Math.sqrt(ss/n)>0.01*r+0.02||r<0.5||tmax-tmin<0.05)continue;
    const tm=tsum/n,p=add(add(mul(u,cx),mul(w,cy)),mul(ax,tm));
    out.push({r,p,a:ax,t0:tmin,t1:tmax});
  }
  // merge split faces of the same cylinder
  const merged=[];
  for(const c of out){
    const m=merged.find(k=>Math.abs(k.r-c.r)<0.01&&Math.abs(dot(k.a,c.a))>0.9999&&len(sub(sub(k.p,c.p),mul(k.a,dot(sub(k.p,c.p),k.a))))<0.01);
    if(m){m.t0=Math.min(m.t0,c.t0);m.t1=Math.max(m.t1,c.t1);}else merged.push(c);
  }
  return merged;
}
function coaxPairs(parts,cyls,gaps){
  const res=[];
  for(let i=0;i<parts.length;i++)for(let j=i+1;j<parts.length;j++){
    const A=parts[i].bbox,B=parts[j].bbox;
    if([0,1,2].some(k=>Math.max(A[k]-B[k+3],B[k]-A[k+3])>3))continue;
    for(const ca of cyls[i])for(const cb of cyls[j]){
      if(Math.abs(dot(ca.a,cb.a))<0.9995||ca.r<1||cb.r<1||Math.abs(ca.r-cb.r)>=1.5)continue;
      const d=sub(cb.p,ca.p),perp=sub(d,mul(ca.a,dot(d,ca.a))),off=len(perp);
      if(off>=3)continue;
      // axial ranges on a common axis
      const sg=Math.sign(dot(ca.a,cb.a));
      const tb0=sg>0?cb.t0:-cb.t1,tb1=sg>0?cb.t1:-cb.t0;
      const lo=Math.max(ca.t0,tb0),hi=Math.min(ca.t1,tb1);
      if(hi-lo<=0.5)continue;
      const mid=(lo+hi)/2,loc=add(add(ca.p,mul(ca.a,mid-dot(ca.p,ca.a))),mul(perp,0.5));
      res.push({a:i,b:j,offset:+off.toFixed(4),ra:+ca.r.toFixed(3),rb:+cb.r.toFixed(3),loc:loc.map(v=>+v.toFixed(2))});
    }
  }
  return res;
}

/* ================= main entry ================= */
E.run=async function(buf,opts){
  opts=opts||{};const progress=opts.progress||(()=>{});
  const ext=(opts.fileName||'model.step').split('.').pop().toLowerCase();
  progress('Loading the CAD reader',0.02);
  const factory=opts.factory||root.occtimportjs;
  const occt=await factory(opts.moduleOptions||{});
  progress('Reading the file and building meshes',0.08);
  const u8=new Uint8Array(buf);
  const prm={linearUnit:'millimeter',linearDeflectionType:'absolute_value',linearDeflection:opts.deflection||0.05,angularDeflection:0.3};
  const res=ext==='igs'||ext==='iges'?occt.ReadIgesFile(u8,prm):ext==='brep'?occt.ReadBrepFile(u8,prm):occt.ReadStepFile(u8,prm);
  if(!res||!res.success||!res.meshes.length) throw new Error('The CAD reader could not read this file.');
  progress('Finding the assembly structure',0.25);
  let tree=null;
  if(ext==='step'||ext==='stp'){try{tree=E.parseStepTree(new TextDecoder('latin1').decode(u8));}catch(e){tree=null;}}
  const lib={};libraryPaths(res.root,[],lib);
  const leaves=[];if(tree)leavesWithPath(tree,[],leaves);
  const queue={};leaves.forEach(l=>(queue[l.name]=queue[l.name]||[]).push(l.path));
  const parts=res.meshes.map((m,i)=>{
    const pos=new Float32Array(m.attributes.position.array),idx=new Uint32Array(m.index.array);
    const nrmA=m.attributes.normal?new Float32Array(m.attributes.normal.array):null;
    let path=queue[m.name]&&queue[m.name].length?queue[m.name].shift():null;
    if(!path||!path.length)path=lib[i]||['Assembly'];
    const bb=[Infinity,Infinity,Infinity,-Infinity,-Infinity,-Infinity];
    for(let v=0;v<pos.length;v+=3)for(let k=0;k<3;k++){if(pos[v+k]<bb[k])bb[k]=pos[v+k];if(pos[v+k]>bb[k+3])bb[k+3]=pos[v+k];}
    return {id:i,name:m.name||('Part '+(i+1)),path,pos,idx,nrmA,faces:m.brep_faces,bbox:bb};
  });
  // make sure every part has the same root so the tree has one top
  const top=parts[0].path[0];parts.forEach(p=>{if(p.path[0]!==top)p.path=[top].concat(p.path);});
  progress('Building spatial indexes',0.35);
  parts.forEach(p=>p.bvh=buildBVH(p.pos,p.idx));
  progress('Finding holes and shafts',0.45);
  const cyls=parts.map(cylindersOf);
  const cutd=opts.search||25;
  const pairs=[];const n=parts.length;let done=0;const total=n*(n-1)/2;
  for(let i=0;i<n;i++){
    for(let j=i+1;j<n;j++){
      done++;
      const A=parts[i],B=parts[j];
      if([0,1,2].some(k=>Math.max(A.bbox[k]-B.bbox[k+3],B.bbox[k]-A.bbox[k+3])>cutd))continue;
      const q=query(A,B,cutd);
      if(!q.cross&&q.dist>=cutd)continue;
      const rec={a:i,b:j,gap:+q.dist.toFixed(4),cross:q.cross,depth:0,loc:null};
      if(q.cross){
        rec.depth=+Math.max(depthInto(A,B),depthInto(B,A)).toFixed(3);
        const c=q.cpts.reduce((s,p)=>add(s,p),[0,0,0]);rec.loc=mul(c,1/q.cpts.length).map(v=>+v.toFixed(2));
      } else rec.loc=mul(add(q.ca,q.cb),.5).map(v=>+v.toFixed(2));
      pairs.push(rec);
    }
    if(i%2===0)progress('Checking '+(i+1)+' of '+n+' parts against their neighbours',0.5+0.4*done/Math.max(1,total));
  }
  progress('Comparing hole and shaft axes',0.93);
  const coax=coaxPairs(parts,cyls);
  progress('Done',1);
  return {
    name:top,
    parts:parts.map(p=>({id:p.id,name:p.name,path:p.path,mesh:{p:p.pos,i:p.idx,n:p.nrmA},bbox:p.bbox,faces:p.faces?p.faces.length:0,cyl:cyls[p.id].length})),
    pairs,coax,stats:{triangles:parts.reduce((s,p)=>s+p.idx.length/3,0),deflection:prm.linearDeflection,search:cutd,structure:tree?'step-tree':'reader'}
  };
};
if(typeof module!=='undefined')module.exports=E;
root.Engine=E;
})(typeof self!=='undefined'?self:globalThis);
