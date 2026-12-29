// Independent re-implementation (JavaScript, written from the description in Section 10.1a, not from emo_review_checks.py):
// W1 between the two laws of the Stage 8 witness under d_Z(w,m;w',m') = |w-w'| + [m != m'], by integer min-cost flow (successive shortest paths).
// Masses are integers in units of 1/40.  Expected: cost 28 units = 28/40 = 7/10.
const ms = [[0,0],[1,0],[0,1],[1,1]];
const q1 = [1,2,8,9];                       // units of Q(omega=1, M=m) = (1/4) * Pr(omega=1|m) with Pr = 1/10,1/5,4/5,9/10
const pts = []; for (let i=0;i<4;i++) for (const w of [0,1]) pts.push({w, m:i});
const Q = pts.map(p => p.w===1 ? q1[p.m] : 10-q1[p.m]);
const P = pts.map(p => p.w===1 ? 10-q1[p.m] : q1[p.m]);          // P: conditional probabilities swapped
const cost = (a,b) => Math.abs(pts[a].w-pts[b].w) + (pts[a].m!==pts[b].m ? 1 : 0);
const n = pts.length, INF = 1e9;
// build bipartite: nodes 0..n-1 = sources, n+2.. = sinks
const g2 = Array.from({length:2*n+2}, () => []); const E = [];
const S2 = 2*n, T2 = 2*n+1;
function add2(u,v,cap,c){ g2[u].push(E.length); E.push({v,cap,c}); g2[v].push(E.length); E.push({v:u,cap:0,c:-c}); }
for (let i=0;i<n;i++) add2(S2,i,Q[i],0);
for (let j=0;j<n;j++) add2(n+j,T2,P[j],0);
for (let i=0;i<n;i++) for (let j=0;j<n;j++) add2(i,n+j,INF,cost(i,j));
let total = 0, flow = 0;
while (true) {
  const dist = new Array(2*n+2).fill(INF), prev = new Array(2*n+2).fill(-1); dist[S2]=0;
  for (let it=0; it<2*n+2; it++) { let ch=false;
    for (let u=0;u<2*n+2;u++) if (dist[u]<INF) for (const id of g2[u]) { const e=E[id]; if (e.cap>0 && dist[u]+e.c<dist[e.v]) { dist[e.v]=dist[u]+e.c; prev[e.v]=id; ch=true; } }
    if(!ch) break; }
  if (dist[T2]>=INF) break;
  let f = INF, v = T2; while (v!==S2) { const id=prev[v]; f=Math.min(f,E[id].cap); v=E[id^1].v; }
  v = T2; while (v!==S2) { const id=prev[v]; E[id].cap-=f; E[id^1].cap+=f; v=E[id^1].v; }
  flow += f; total += f*dist[T2];
}
console.log(`total mass ${Q.reduce((a,b)=>a+b)}/40 and ${P.reduce((a,b)=>a+b)}/40; transported ${flow}/40; minimum cost ${total}/40 = ${total/40}`);
// marginal W1 over omega only (should be 0): marginals of omega
const mq = pts.reduce((s,p,i)=>s+(p.w===1?Q[i]:0),0), mp = pts.reduce((s,p,i)=>s+(p.w===1?P[i]:0),0);
console.log(`marginal Pr(omega=1): Q ${mq}/40, P ${mp}/40; difference ${(mq-mp)/40}`);
