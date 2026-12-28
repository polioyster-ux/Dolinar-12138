// Run with Node.js. Every division below has nonnegative operands.
const assert=require('node:assert/strict');
const speeds=[749864,760529,771394,782464,793747,805249,816977,828937,841143,853596,866310,879294,892555,906105,919954,934115,948598,963419,978590,994124,1010036,1026343,1043062,1060212,1077809,1095874,1114428,1133494,1153094,1173254,1193999,1215357,1237357,1260028,1283404,1307519,1332408,1358105,1384652,1412088,1440456,1469797,1500157,1531584,1564123,1597822,1632734,1668907,1706394,1745246,1785513,1827249,1870506,1915335,1961789,2009917,2059770,2111400,2164852,2220180,2277430,2336650,2397891,2461198];
const Q=10n**23n;
const floorMul=(x,y)=>x*y/Q, up=(x,y)=>(x*y+Q-1n)/Q;
function logLower(x){
  assert(x>=Q);
  const a=(x-Q)*Q/(x+Q), b=floorMul(a,a);
  let t=a, sum=0n;
  for(let i=1n;i<150n;i+=2n){sum+=t/i;t=floorMul(t,b);}
  return 2n*sum;
}
function expMinus(x){
  assert(x>=0n && x<=Q);
  let p=Q,s=Q;
  for(let i=1n;i<=24n;i++){
    p=floorMul(p,x)/i;
    s+=i%2n===1n?-p:p;
  }
  // Term errors are < 2 units each. Degree-24 alternating remainder < 1 unit.
  return [s-50n,s+50n];
}
const steps=1024n, dt=9n*Q/(10n*64n*steps);
assert(dt*10n*64n*steps===9n*Q);
let time=0n,y=0n,J=0n;
for(const m of speeds){
  const v=BigInt(m)*(Q/1000000n);
  for(let j=0n;j<steps;j++){
    assert((2n*v*dt)%Q===0n);
    const next=y+floorMul(2n*v,dt);
    const a=v-y,b=v-next;
    const cost=Q+up(up(v,v),((a*a>b*b?a*a:b*b)+Q-1n)/Q)-logLower(2n*v-next)/2n;
    assert(cost>0n);
    J+=up(dt,up(expMinus(time)[1],cost));
    time+=dt;y=next;
  }
}
J-=floorMul(expMinus(time)[0],logLower(y))/2n;
console.log('Upper bound on V(0) in units of 1e-23',J);
assert(8n*J<Q+logLower(8n*104n*Q/100n));
console.log('Certified upper bound on the limit < 1.04');


