// Independent test (JavaScript) of the DATA FILE tqbf_machine_table.csv: a fresh table-driven interpreter that reads only the CSV, and a fresh QBF evaluator.
// Input tape: V_0..V_{n-1} # R_1 | ... | R_m $ , with V symbols named V[<q>f x0 a0] (leftmost carries the letter f) as in the CSV.
const fs = require('fs');
function parseCSV(t){ const rows=[]; let row=[],f='',q=false; for(let i=0;i<t.length;i++){ const ch=t[i]; if(q){ if(ch==='"'){ if(t[i+1]==='"'){f+='"';i++;} else q=false;} else f+=ch; } else if(ch==='"') q=true; else if(ch===','){row.push(f);f='';} else if(ch==='\n'){row.push(f);rows.push(row);row=[];f='';} else if(ch!=='\r') f+=ch; } if(f.length||row.length){row.push(f);rows.push(row);} return rows; }
const rows = parseCSV(fs.readFileSync(process.argv[2]||'../tqbf_machine_table.csv','utf8')); rows.shift();
const T = new Map(); for (const [s,r,s2,w,m] of rows) T.set(s+'\u0001'+r,[s2,w,+m]);
function runTape(tape){ tape=tape.slice(); let st='START',pos=0,steps=0; const L=tape.length;
  while(st!=='ACC'&&st!=='REJ'){ const tr=T.get(st+'\u0001'+tape[pos]); if(!tr) return 'STUCK'; [st,tape[pos]]=[tr[0],tr[1]]; pos+=tr[2]; steps++; if(pos<0||pos>=L) return 'OUT'; if(steps>5e6) return 'TIMEOUT'; }
  return st==='ACC'; }
const vsym = (q,first)=>`V[${q}${first?'f':''}x0a0]`;
function encode(prefix,clauses){ const t=prefix.map((q,i)=>vsym(q,i===0)); t.push('S[#]'); clauses.forEach((c,j)=>{ for(const x of c) t.push(`C[${x}]`); t.push(j<clauses.length-1?'S[|]':'S[$]'); }); return t; }
function qbf(prefix,clauses){ const n=prefix.length; const sat=a=>clauses.every(c=>[...c].some((x,i)=>(x==='P'&&a[i])||(x==='N'&&!a[i])));
  const rec=(i,a)=>{ if(i===n) return sat(a); const r0=rec(i+1,[...a,false]), r1=rec(i+1,[...a,true]); return prefix[i]==='E'?(r0||r1):(r0&&r1); }; return rec(0,[]); }
let seed=99; const rnd=()=>{ seed=(Math.imul(seed,1664525)+1013904223)>>>0; return seed/4294967296; }; const ri=n=>Math.floor(rnd()*n);
let tot=0,bad=0,tr=0,fl=0;
function check(p,c){ const got=runTape(encode(p,c)), want=qbf(p,c); tot++; if(got!==want) bad++; want?tr++:fl++; }
function* prefixes(n){ for(let m=0;m<2**n;m++) yield Array.from({length:n},(_,i)=>(m>>i)&1?'A':'E'); }
const letters='0PN';
for (const n of [1,2]) for (const p of prefixes(n)) { const cl=[...(function*(){ for(let m=0;m<3**n;m++){ let s='',x=m; for(let i=0;i<n;i++){ s+=letters[x%3]; x=Math.floor(x/3);} yield s; } })()];
  for (let m=1;m<=3;m++) { const idx=new Array(m).fill(0); const go=()=>{ check(p,idx.map(i=>cl[i])); for(let k=m-1;k>=0;k--){ if(++idx[k]<cl.length) return true; idx[k]=0; } return false; }; while(go()); } }
for (let t=0;t<4000;t++){ const n=3+ri(4), m=1+ri(5); const p=Array.from({length:n},()=>ri(2)?'A':'E'); const cl=Array.from({length:m},()=>Array.from({length:n},()=>letters[ri(3)]).join('')); check(p,cl); }
console.log(`table rows read: ${T.size}; instances: ${tot} (true ${tr}, false ${fl}); disagreements with the independent QBF evaluator, STUCK, OUT or TIMEOUT: ${bad}`);
