const fs=require('fs');
const c=require('./content.js');
const N=c.refs.length;

// Document order, exactly as build.js emits it.
function textFields(obj){
  const out=[];
  out.push(['abstract', ()=>obj.abstract, v=>obj.abstract=v]);
  obj.sections.filter(Boolean).forEach((s,i)=>{
    out.push([`sections[${i}].h`, ()=>s.h, v=>s.h=v]);
    (s.p||[]).forEach((_,j)=>out.push([`sections[${i}].p[${j}]`, ()=>s.p[j], v=>s.p[j]=v]));
  });
  ['fig1','fig2','fig3','fig4','fig5','fig6'].forEach(k=>out.push([k, ()=>obj[k], v=>obj[k]=v]));
  [['table1Title','table1'],['table2Title','table2'],['table3Title','table3']].forEach(([t,r])=>{
    out.push([t, ()=>obj[t], v=>obj[t]=v]);
    (obj[r]||[]).forEach((row,ri)=>row.forEach((_,ci)=>
      out.push([`${r}[${ri}][${ci}]`, ()=>obj[r][ri][ci], v=>obj[r][ri][ci]=v])));
  });
  obj.decl.forEach((d,i)=>out.push([`decl[${i}][1]`, ()=>d[1], v=>d[1]=v]));
  return out;
}

const F=textFields(c);
const CITE=/\[(\d+(?:\s*,\s*\d+)*)\]/g;

// 1. first-mention order
const seen=[]; let total=0;
for(const [name,get] of F){
  const t=get(); if(typeof t!=='string') continue;
  let m; CITE.lastIndex=0;
  while((m=CITE.exec(t))){
    total++;
    for(const part of m[1].split(',')){
      const n=parseInt(part.trim(),10);
      if(!seen.includes(n)) seen.push(n);
    }
  }
}
console.log('citation instances found :', total);
console.log('distinct refs cited      :', seen.length, 'of', N);
const missing=[...Array(N).keys()].map(i=>i+1).filter(n=>!seen.includes(n));
const extra=seen.filter(n=>n<1||n>N);
if(missing.length) console.log('NOT CITED               :', missing.join(', '));
if(extra.length)    console.log('OUT OF RANGE            :', extra.join(', '));
if(missing.length||extra.length){ console.error('refusing to renumber'); process.exit(1); }

// 2. mapping old -> new
const map={}; seen.forEach((old,i)=>map[old]=i+1);
const moved=Object.entries(map).filter(([o,n])=>+o!==n);
console.log('references that move     :', moved.length);
console.log('mapping                  :', seen.map((o,i)=>o===i+1?`${o}`:`${o}->${i+1}`).join(' '));

// 3. apply to text, and convert to parentheses as Frontiers requires
let applied=0;
for(const [name,get,set] of F){
  const t=get(); if(typeof t!=='string') continue;
  const nt=t.replace(CITE,(whole,inner)=>{
    applied++;
    const ns=inner.split(',').map(x=>map[parseInt(x.trim(),10)]).sort((a,b)=>a-b);
    return '('+ns.join(',')+')';
  });
  if(nt!==t) set(nt);
}
console.log('citation instances rewritten:', applied);

// 4. reorder the reference list and rewrite each leading number
const byOld={}; c.refs.forEach((r,i)=>byOld[i+1]=r);
const out=new Array(N);
for(const [o,n] of Object.entries(map)){
  const body=byOld[+o].replace(/^\s*\d+\.\s*/,'');
  out[n-1]=n+'. '+body;
}
if(out.some(x=>x===undefined)){ console.error('gap in renumbered list'); process.exit(1); }
c.refs=out;

fs.writeFileSync('content.js','module.exports = '+JSON.stringify(c,null,1)+';\n');
fs.writeFileSync(require('path').join(__dirname,'renumber_map.json'), JSON.stringify({map, order:seen}, null, 1));
console.log('written content.js');
