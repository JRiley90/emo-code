// Independent check (JavaScript, BigInt) of the hypotheses of Theorem J.1, by a route different from emo_s303b_*.py:
// image rectangles are obtained by EVALUATING eta(Phi(x)) at extreme points of each depth cylinder (tails constant at the minimum or maximum digit,
// and random interior digits), not from the affine formulas; the bounding rectangles are compared with the Moore rectangle of the image cylinder, and
// Moore rectangles of different image cylinders are tested for disjointness.  Window {-2,-1,0}, shifts {-1,0,1}, alphabet size b=2, B=5.
const b = 2, B = BigInt(2*b+1), alpha = s => BigInt(2*s+1);
const K = 24;                                    // finitely many explicit digits each side; constant tail beyond
const BK = B ** BigInt(K+1), DEN = BK * (B-1n);   // common denominator of all numbers below
function eta(get, tail){                          // get(i) for -K..K ; tail = constant digit beyond
  let u = 0n, v = 0n;
  for (let i=0;i<K;i++) u += alpha(get(i)) * B**BigInt(K+1-(i+1)) * (B-1n);
  u += alpha(tail) * B;                           // alpha(tail)*B^{-K}/(B-1) scaled by DEN = B^{K+1}(B-1):  B^{-K}/(B-1) * B^{K+1}(B-1) = B
  for (let i=1;i<=K;i++) v += alpha(get(-i)) * B**BigInt(K+1-i) * (B-1n);
  v += alpha(tail) * B;
  return [u, v];
}
function mulberry(a){ return function(){ a|=0; a=a+0x6D2B79F5|0; let t=Math.imul(a^a>>>15,1|a); t=t+Math.imul(t^t>>>7,61|t)^t; return ((t^t>>>14)>>>0)/4294967296; } }
const rnd = mulberry(12345);
const WINS = []; for (let x2=0;x2<b;x2++) for (let x1=0;x1<b;x1++) for (let x0=0;x0<b;x0++) WINS.push([x2,x1,x0]);
function randomInjective(){                       // randomised backtracking, different order of exploration from the Python script
  const order = WINS.map((w,i)=>i).sort(()=>rnd()-0.5); const asg = new Array(8); const specs = [];
  const cand = []; for (const p of WINS) for (const d of [-1,0,1]) cand.push([p,d]);
  const spec = (p,d)=>({[-2-d]:p[0],[-1-d]:p[1],[0-d]:p[2]});
  const dis = (s,t)=>Object.keys(s).some(k=>k in t && s[k]!==t[k]);
  function rec(i){ if(i===8) return true; const ci=cand.slice().sort(()=>rnd()-0.5);
    for (const [p,d] of ci){ const sp=spec(p,d); if(specs.every(t=>dis(sp,t))){ asg[order[i]]=[p,d]; specs.push(sp); if(rec(i+1)) return true; specs.pop(); } } return false; }
  return rec(0) ? asg : null;
}
function applyPhi(asg, get){                     // returns new getter and the window used
  const w = [get(-2),get(-1),get(0)]; const wi = WINS.findIndex(x=>x[0]===w[0]&&x[1]===w[1]&&x[2]===w[2]); const [p,d] = asg[wi];
  const g = i => { const j = i + d; if (j===-2) return p[0]; if (j===-1) return p[1]; if (j===0) return p[2]; return get(j); }; // (Phi x)_i = (G x)_{i+d}
  return g;
}
function mooreRect(spec, P, Q){                    // spec: position->symbol for positions -Q..P-1 ; rectangle [ulo,ulo+B^-P] x [vlo,vlo+B^-Q], scaled by DEN
  let ulo = 0n, vlo = 0n;
  for (let i=0;i<P;i++) ulo += alpha(spec[i]) * B**BigInt(K+1-(i+1)) * (B-1n);
  for (let i=1;i<=Q;i++) vlo += alpha(spec[-i]) * B**BigInt(K+1-i) * (B-1n);
  return {ulo, uhi: ulo + B**BigInt(K+1-P)*(B-1n), vlo, vhi: vlo + B**BigInt(K+1-Q)*(B-1n)};
}
const touch = (r,s)=> r.ulo<=s.uhi && s.ulo<=r.uhi && r.vlo<=s.vhi && s.vlo<=r.vhi;
const inOpen = r => r.ulo>0n && r.uhi<DEN && r.vlo>0n && r.vhi<DEN;
let maps=0, bad=0, pairsTouch=0, outside=0, extremeOutside=0, checkedPoints=0;
for (const [P,Q] of [[2,3],[3,3],[2,4]]) {
  for (let t=0;t<25;t++){
    const asg = randomInjective(); if(!asg) continue; maps++;
    const rects=[]; 
    for (let code=0; code<2**(P+Q); code++){
      const spec={}; let c=code; for (let i=-Q;i<P;i++){ spec[i]=c&1; c>>=1; }
      const w=[spec[-2],spec[-1],spec[0]]; const wi=WINS.findIndex(x=>x[0]===w[0]&&x[1]===w[1]&&x[2]===w[2]); const [pp,d]=asg[wi];
      // image cylinder spec: positions -Q-d .. P-1-d ; (Phi x)_i = (Gx)_{i+d}
      const ispec={}; for (let i=-Q-d;i<=P-1-d;i++){ const j=i+d; ispec[i] = j===-2?pp[0]: j===-1?pp[1]: j===0?pp[2]: spec[j]; }
      const Pimg=P-d, Qimg=Q+d; const R=mooreRect(ispec,Pimg,Qimg); rects.push(R);
      if(!inOpen(R)) outside++;
      // extreme points of the cylinder: free digits at constant tails min/max and random
      for (const mode of [0,1,2,2,2]) {
        const free={}; for (let i=-K;i<=K;i++) free[i] = (i in spec) ? spec[i] : (mode===0?0: mode===1? b-1 : Math.floor(rnd()*b));
        const tail = mode===0?0: mode===1? b-1 : Math.floor(rnd()*b);
        // beyond +-K the digits are the constant tail; eta uses get(i) inside -K..K and tail beyond. Phi shifts by at most 1, so positions up to K-1 stay explicit.
        const get = i => (i>=-K && i<=K) ? free[i] : tail;
        const g = applyPhi(asg, get); const [u,v] = eta(i=> (i>=-K+1 && i<=K-1) ? g(i) : tail, tail);
        checkedPoints++;
        if (!(u>=R.ulo*1n && u<=R.uhi && v>=R.vlo && v<=R.vhi)) extremeOutside++;
      }
    }
    for (let i=0;i<rects.length;i++) for (let j=i+1;j<rects.length;j++) if (touch(rects[i],rects[j])) pairsTouch++;
  }
}
console.log(`maps tested ${maps}; image rectangles outside the open square: ${outside}; touching image-rectangle pairs: ${pairsTouch}; sample points ${checkedPoints}, outside their predicted image rectangle: ${extremeOutside}`);
