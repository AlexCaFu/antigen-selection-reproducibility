const before=require(require('path').join(__dirname,'..','build','content.js'));
const after =require('./content_v16.js');
const N=before.refs.length;
// Stable identity of a reference: its DOI, or for the one entry without one, its URL.
const key=r=>{
  const d=(r.match(/10\.\d{4,9}\/[^\s).]+/)||[])[0];
  if(d) return 'doi:'+d.replace(/[.,]+$/,'');
  const u=(r.match(/https?:\/\/\S+/)||[])[0];
  return u? 'url:'+u.replace(/[.,)]+$/,'') : 'txt:'+r.slice(0,50);
};
function fields(o,re){
  const out=[]; const push=(n,v)=>{ if(typeof v==='string') out.push([n,v]); };
  push('abstract',o.abstract);
  o.sections.filter(Boolean).forEach((s,i)=>{ push(`s${i}.h`,s.h); (s.p||[]).forEach((p,j)=>push(`s${i}.p${j}`,p)); });
  ['fig1','fig2','fig3','fig4','fig5','fig6'].forEach(k=>push(k,o[k]));
  [['table1Title','table1'],['table2Title','table2'],['table3Title','table3']].forEach(([t,r])=>{
    push(t,o[t]); (o[r]||[]).forEach((row,ri)=>row.forEach((cell,ci)=>push(`${r}${ri}${ci}`,cell))); });
  o.decl.forEach((d,i)=>push(`decl${i}`,d[1]));
  return out;
}
const FB=fields(before), FA=fields(after);
let fail=0; const say=(ok,m)=>{ console.log((ok?'PASS   ':'FAIL   ')+m); if(!ok)fail++; };
say(FB.length===FA.length, `field count unchanged (${FB.length})`);

let bad=[];
for(let k=0;k<FB.length;k++){
  const ob=[...FB[k][1].matchAll(/\[(\d+(?:\s*,\s*\d+)*)\]/g)].flatMap(m=>m[1].split(',').map(x=>parseInt(x,10)));
  const oa=[...FA[k][1].matchAll(/\((\d+(?:\s*,\s*\d+)*)\)/g)].flatMap(m=>m[1].split(',').map(x=>parseInt(x,10)));
  const kb=ob.map(n=>key(before.refs[n-1])).sort();
  const ka=oa.map(n=>key(after.refs[n-1])).sort();
  if(JSON.stringify(kb)!==JSON.stringify(ka)) bad.push([FB[k][0],kb,ka]);
}
say(bad.length===0, `every citation still resolves to the same DOI (${FB.length} fields)`);
bad.slice(0,6).forEach(b=>console.log('        ',b[0],'\n           was',b[1].join(' '),'\n           now',b[2].join(' ')));

const kb=before.refs.map(key).sort(), ka=after.refs.map(key).sort();
say(JSON.stringify(kb)===JSON.stringify(ka), `the set of 28 cited works is unchanged`);
say(new Set(ka).size===N, 'no duplicated work');
say(after.refs.every((r,i)=>r.trim().startsWith((i+1)+'. ')), 'each entry numbered by position');
const seen=[]; FA.forEach(([n,v])=>{ for(const m of v.matchAll(/\((\d+(?:\s*,\s*\d+)*)\)/g)) for(const p of m[1].split(',')){ const x=parseInt(p,10); if(!seen.includes(x)) seen.push(x);} });
say(seen.every((x,i)=>x===i+1) && seen.length===N, `first mention order is 1..${N}`);
say(!FA.some(([n,v])=>/\[\d+(\s*,\s*\d+)*\]/.test(v)), 'no square-bracket citations remain');
say(after.refs.every(r=>!/doi:\S/.test(r)), 'every doi has a space after the colon');
say(!after.refs.some(r=>/;\s*(19|20)\d{2}\./.test(r)), 'no entry left in NLM year form');
console.log(fail===0?'\nALL VERIFIED':`\n${fail} FAILED`);
process.exit(fail?1:0);
