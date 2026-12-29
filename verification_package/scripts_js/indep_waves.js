// Independent re-implementation (JavaScript) of the signal-wave rule phi+ of Appendix J.2, written from the prose description, with its own random generator.
// Tests: (A) single-head rings track a direct Turing-machine simulation, same ACC arrival time, no ERR except on boundary exit;
//        (B) exhaustive two-head configurations of a 6-cell ring for several machines: first ERR no later than the bound of Theorem J.3(b);
//        (C) random 3-head configurations: the bound with the smallest consecutive distance.
function rng(a){ return function(){ a|=0; a=a+0x9E3779B9|0; let t=a^a>>>16; t=Math.imul(t,0x21f0aaad); t^=t>>>15; t=Math.imul(t,0x735a2d97); t^=t>>>15; return (t>>>0)/4294967296; }; }
const R = rng(777); const ri = n => Math.floor(R()*n);
function randMachine(Q,S){ const d={}; for(let q=0;q<Q;q++) for(let a=0;a<S;a++) d[q+','+a] = q>=Q-2 ? [q,a,0] : [ri(Q),ri(S),ri(3)-1]; return d; }
const mk = (a,h,c,b,r,l) => ({a,h,c,b,r,l});
function build(tape, heads){ const N=tape.length; return tape.map((a,i)=>mk(a, heads[i]===undefined?null:heads[i], 'OK', i===0?'L':(i===N-1?'R':'I'), false, false)); }
const okTriple = new Set(['R,L,I','L,I,I','I,I,I','I,I,R','I,R,L','L,I,R']);
function stepRing(cfg, delta, Q){
  const N=cfg.length, qacc=Q-2; const out=new Array(N);
  const mv = cell => cell.h===null ? null : delta[cell.h+','+cell.a];
  for (let i=0;i<N;i++){
    const l=cfg[(i+N-1)%N], c=cfg[i], r=cfg[(i+1)%N];
    let bad = [l,c,r].some(x=>x.c==='ERR');
    if(!bad && [l,c,r].filter(x=>x.h!==null).length>1) bad=true;
    if(!bad && !okTriple.has([l.b,c.b,r.b].join(','))) bad=true;
    if(!bad) for (const x of [l,c,r]){ const m=mv(x); if(m && m[2]===-1 && x.b==='L') bad=true; if(m && m[2]===1 && x.b==='R') bad=true; }
    if(!bad && c.r && c.l) bad=true;
    if(!bad && c.r && r.l && c.b!=='R') bad=true;
    if (bad){ out[i]=mk(c.a,null,'ERR',c.b,false,false); continue; }
    const ctl = (l.c==='ACC'||c.c==='ACC'||r.c==='ACC'||c.h===qacc) ? 'ACC':'OK';
    const nr = c.b!=='L' && (l.r || l.h!==null), nl = c.b!=='R' && (r.l || r.h!==null);
    let a=c.a, h=null;
    if (c.h!==null){ const [q2,w,d]=delta[c.h+','+c.a]; a=w; h = d===0 ? q2 : null; }
    else if (l.h!==null && delta[l.h+','+l.a][2]===1) h = delta[l.h+','+l.a][0];
    else if (r.h!==null && delta[r.h+','+r.a][2]===-1) h = delta[r.h+','+r.a][0];
    out[i]=mk(a,h,ctl,c.b,nr,nl);
  }
  return out;
}
function tmRun(delta,Q,tape,pos,T){ tape=tape.slice(); const N=tape.length; let q=0; const tr=[{tape:tape.slice(),pos,q}]; let fault=false;
  for(let t=0;t<T;t++){ const [q2,w,d]=delta[q+','+tape[pos]]; const np=pos+d; if((np<0||np>=N)&&d!==0){fault=true;break;} tape[pos]=w; pos=np; q=q2; tr.push({tape:tape.slice(),pos,q}); } return {tr,fault}; }
// A
let A={n:0,steps:0,bad:0,spurious:0,acc:0,fault:0};
for (let t=0;t<3000;t++){
  const Q=3+ri(4), S=2+ri(2), N=3+ri(7); const d=randMachine(Q,S); const tape=Array.from({length:N},()=>ri(S)); const pos=ri(2)?0:ri(N);
  const {tr,fault}=tmRun(d,Q,tape,pos,50); let cfg=build(tape,{[pos]:0}); let tacc=null,pacc=0,first0=null; A.n++;
  for (let k=0;k<tr.length;k++){
    if(k>0) cfg=stepRing(cfg,d,Q);
    const hs=cfg.map((c,i)=>c.h===null?null:[i,c.h]).filter(x=>x);
    const okk = hs.length===1 && hs[0][0]===tr[k].pos && hs[0][1]===tr[k].q && cfg.every((c,i)=>c.a===tr[k].tape[i]) && cfg.every(c=>c.c!=='ERR');
    if(!okk){A.bad++;break;} if(tacc===null && tr[k].q===Q-2){tacc=k;pacc=tr[k].pos;} if(first0===null && cfg[0].c==='ACC') first0=k; A.steps++;
  }
  for (let k=tr.length;k<tr.length+2*N+3;k++){ cfg=stepRing(cfg,d,Q); if(!fault && cfg.some(c=>c.c==='ERR')){A.spurious++;break;} if(first0===null && cfg[0].c==='ACC' && !fault) first0=k; }
  if(fault){A.fault++; if(!cfg.some(c=>c.c==='ERR')) A.bad++;} else if(tacc!==null){A.acc++; if(first0!==tacc+1+Math.min(pacc,N-pacc)) A.bad++;} else if(first0!==null) A.bad++;
}
console.log('A single-head runs:',JSON.stringify(A));
function firstErr(cfg,d,Q,H){ for(let t=0;t<=H;t++){ if(cfg.some(c=>c.c==='ERR')) return t; cfg=stepRing(cfg,d,Q);} return null; }
const bound = ps => { ps=ps.slice().sort((a,b)=>a-b); let best=null; for(let i=0;i+1<ps.length;i++){ const dd=ps[i+1]-ps[i]; const bb = dd<=2?1:Math.ceil((dd-1)/2)+1; best = best===null?bb:Math.min(best,bb);} return best; };
// B
let B2={cfgs:0,viol:0};
for (let m=0;m<6;m++){ const Q=3,S=2,N=6; const d=randMachine(Q,S);
  for(let p1=0;p1<N;p1++) for(let p2=p1+1;p2<N;p2++) for(let q1=0;q1<Q;q1++) for(let q2=0;q2<Q;q2++) for(let code=0;code<2**N;code++){
    const tape=Array.from({length:N},(_,i)=>(code>>i)&1); const fe=firstErr(build(tape,{[p1]:q1,[p2]:q2}),d,Q,N+3); B2.cfgs++; if(fe===null||fe>bound([p1,p2])) B2.viol++; } }
console.log('B exhaustive two-head, ring of 6:',JSON.stringify(B2));
// C
let C3={cfgs:0,viol:0};
for (let t=0;t<8000;t++){ const Q=3+ri(4),S=2+ri(2),N=7+ri(8); const d=randMachine(Q,S); const ps=new Set(); while(ps.size<3) ps.add(ri(N)); const heads={}; for(const p of ps) heads[p]=ri(Q);
  const tape=Array.from({length:N},()=>ri(S)); const fe=firstErr(build(tape,heads),d,Q,N+3); C3.cfgs++; if(fe===null||fe>bound([...ps])) C3.viol++; }
console.log('C random three-head configurations:',JSON.stringify(C3));
