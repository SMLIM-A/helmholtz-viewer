const assert=require('node:assert/strict');
const { simulate,solveFDM }=require('./script.js');
const base={f:40,L:50,c:1500,p0:1,N:100};
const cases=[['low',{f:1}],['intermediate',{f:5}],['reference',{}],['high',{f:80,L:100,N:400}]];
for(const [name,params] of cases){
 const d=simulate({...base,...params});
 assert(d.fdm.valid);assert(d.fine.valid);assert.equal(d.fdm.values[0],1);assert.equal(d.fdm.values.at(-1),0);assert(d.exactError<.01);assert(d.gridError<.02);assert(d.fdm.residual<1e-8);
 console.log(name,'analytic %',100*d.exactError,'grid %',100*d.gridError,'residual',d.fdm.residual);
}
const r=simulate({...base,f:30});assert.equal(r.exact,null);assert(r.warnings[0].includes('Exact lossless resonance'));
const N=50;const discrete=2*N*Math.sin(Math.PI/(2*N));assert.equal(solveFDM(N,discrete,1).valid,false);
const coarse=simulate({...base,N:50}),fine=simulate({...base,N:100}),finer=simulate({...base,N:200});
assert(coarse.exactError/fine.exactError>3.8);assert(fine.exactError/finer.exactError>3.8);
const p=simulate({...base,p0:2});assert(Math.abs(p.fdm.values[25]-2*fine.fdm.values[25])<1e-10);
const under=simulate({...base,f:100,L:149,N:25});assert(under.warnings.some(x=>x.includes('Fewer than 10')));
const near=simulate({...base,f:29.8});assert(near.warnings.some(x=>x.includes('Near acoustic resonance')));
console.log('PASS: resonance, discrete singularity, refinement, scaling, under-resolution, near-resonance warnings');
