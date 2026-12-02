/* Frozen-charge step in two dielectric rectangles.
 * Unit width, lengths in nm, relative permittivities, electrode step in mV.
 * Lower lateral contacts and upper gate at fixed voltage, insulated elsewhere.
 * Returns electrode charge jumps (pC/m), mean film potential jump (mV),
 * and the fraction of drain charge at the upper 1/8, 1/4 and 1/2 of the contact.
 * The built-in example needs no trajectory or material fit.
 *
 * Each layer is a cell-centered finite-volume mesh with an explicit
 * interface node at each x. Reflection at side walls diagonalizes
 * the x operator. The vertical difference equation is solved exactly
 * for each Fourier mode. Continuity of normal displacement at the
 * interface gives an n-by-n symmetric system. Cost scales with edge
 * length rather than area when only integrals are requested.
 */
function transform(n) {
  const N = 2*n;
  const cs = Float64Array.from({length:N}, (_,i) => Math.cos(2*Math.PI*i/N));
  const sn = Float64Array.from({length:N}, (_,i) => Math.sin(2*Math.PI*i/N));
  const rev = new Int32Array(N);
  for(let i=1;i<N;i++) rev[i]=(rev[i>>1]>>1)+n*(i&1);
  function fft(a,b,sgn) {
    if(n & (n-1)) {
      // Direct transform also supports small non-radix-2 grids.
      const x=a.slice(), y=b.slice();
      a.fill(0); b.fill(0);
      for(let k=0;k<N;k++) for(let j=0;j<N;j++){
        const t=(k*j)%N;
        a[k]+=cs[t]*x[j]-sgn*sn[t]*y[j];
        b[k]+=cs[t]*y[j]+sgn*sn[t]*x[j];
      }
      return;
    }
    for(let j=1;j<N;j++){
      const k=rev[j];
      if(k>j){
        let t=a[k]; a[k]=a[j]; a[j]=t;
        t=b[k]; b[k]=b[j]; b[j]=t;
      }
    }
    for(let len=2;len<=N;len*=2){
      const h=len/2, stride=N/len;
      for(let j=0;j<N;j+=len)for(let l=j,t=0;l<j+h;l++,t+=stride){
        const r=l+h, u=cs[t]*a[r]-sgn*sn[t]*b[r], v=cs[t]*b[r]+sgn*sn[t]*a[r];
        a[r]=a[l]-u; b[r]=b[l]-v; a[l]+=u; b[l]+=v;
      }
    }
  }
  return function apply(x,sign,D) {
    const a=new Float64Array(N), b=new Float64Array(N);
    for(let i=0;i<n;i++){a[i]=x[i]; a[N-1-i]=sign*x[i];}
    fft(a,b,-1);
    for(let k=0;k<N;k++){a[k]*=D[k]/N; b[k]*=D[k]/N;}
    fft(a,b,1);
    return a.slice(0,n);
  };
}

function solve(n,L=60,tf=12,tb=12,ef=30,eb=70,mV=80,field=false) {
  if(!Number.isInteger(n) || n<4 || n%2 || n>65536 || (n>256 && (n & (n-1))))
    throw Error("Use an even grid from 4 to 256 or a power of two up to 65536");
  if(field && n>256) throw Error("Field export supports n <= 256");
  if(![L,tf,tb,ef,eb].every(a=>Number.isFinite(a) && a>0) || !Number.isFinite(mV))
    throw Error("Expected finite parameters, with positive lengths and permittivities");
  const M=n/2, dzf=tf/M, dzb=tb/M, h=L/n, scale=8.8541878128*mV/1000;
  const modes=f=>Float64Array.from({length:2*n},(_,i)=>f(i));
  const rate=dz=>modes(k=>2*Math.asinh(dz/h*Math.sin(Math.PI*k/(2*n))));
  const a=rate(dzf), b=rate(dzb);
  // Dirichlet-to-Neumann symbols. Bottom is insulated. Gate has unit voltage.
  const film=modes(k=>2*ef/dzf*Math.tanh(a[k]/2)*Math.tanh(M*a[k]));
  const bath=modes(k=>k ? 2*eb/dzb*Math.tanh(b[k]/2)/Math.tanh(M*b[k]) : eb/tb);
  const pre=modes(k=>1/(film[k]+bath[k]));
  const op=transform(n);
  const mean=x=>x.reduce((u,v)=>u+v)/n;
  const dot=(x,y)=>{let s=0; for(let i=0;i<n;i++)s+=x[i]*y[i]; return s;};
  const x=new Float64Array(n), r=x.slice().fill(eb/tb), p=x.slice();
  let previous,it;
  for(it=0;it<250;it++){
    if(dot(r,r)<n*1e-24*(eb/tb)**2) break;
    const v=op(r,-1,pre), w=dot(r,v), beta=it?w/previous:0;
    for(let i=0;i<n;i++)p[i]=v[i]+beta*p[i];
    previous=w;
    const u=op(p,-1,film), t=op(p,1,bath);
    for(let i=0;i<n;i++)u[i]+=t[i];
    const step=w/dot(p,u);
    for(let i=0;i<n;i++){x[i]+=step*p[i]; r[i]-=step*u[i];}
  }
  if(it>=250) throw Error("Interface solve did not converge");
  // Mean height response in the film and partial sums near its upper corner.
  const weights=modes(k=>k? Math.tanh(M*a[k])/(M*Math.sinh(a[k])):1);
  const avg=op(x,-1,weights);
  // Exponentially scaled sinh and cosh ratios for large mode numbers.
  function ratio(shift,s,t) {
    if(t===0) return shift ? 1 : s/M;
    const bracket=u=>shift?1+Math.exp(-2*u):-Math.expm1(-2*u);
    return Math.exp((s-M)*t)*bracket(s*t)/bracket(M*t);
  }
  function fraction(f){
    const j=M*(1-f), lo=Math.floor(j), w=j-lo;
    const s=modes(k=>weights[k]*(1-(1-w)*ratio(false,lo,a[k])
                                      -w*ratio(false,Math.ceil(j),a[k])));
    return op(x,-1,s)[n-1]/avg[n-1];
  }
  const qG=scale*eb*L/tb*(1-mean(x));
  const qD=-2*scale*ef*tf/h*avg[n-1], qS=-2*scale*ef*tf/h*avg[0];
  const out={n,L,tf,tb,ef,eb,mV,qG,qD,qS,vF:mV*mean(avg),kcl:qG+qD+qS,
             F1:fraction(1/8),F2:fraction(1/4),F3:fraction(1/2)};
  if(!Object.values(out).every(Number.isFinite) ||
     Math.abs(out.kcl)>1e-7*Math.max(1,Math.abs(qG))) throw Error("Invalid terminal charges");
  if(field){
    out.map=[];
    const u=x.map(v=>v-1);
    for(let j=0;j<n;j++){
      const f=j<M, z=f?j+.5:n-j-.5, c=f?a:b;
      const D=modes(k=>ratio(f,z,c[k])/Math.cosh(.5*c[k]));
      const y=op(f?x:u,f?-1:1,D);
      out.map.push(Array.from(y,t=>mV*(t+(f?0:1))));
    }
  }
  return out;
}

function example() {
  const grids=[12,24,48,96,192,...Array.from({length:14},(_,j)=>2**(j+3))];
  const base=grids.sort((a,b)=>a-b).map(n=>solve(n));
  const variants=[[60],[30],[120],[60,12,6],[60,12,24],[60,12,12,15],[60,12,12,60]];
  const sweep=variants.map(a=>solve(16384,...a));
  const {map}=solve(192,60,12,12,30,70,80,true);
  return {base,sweep,map};
}

/* Node.js command line. Run in an empty output directory.
 * node step.cjs > jump.json
 * python plot.py jump.json
 *
 * To use other geometries, call solve(n,L,tf,tb,ef,eb,mV,field) from
 * require('./step.cjs'). The model freezes all charge densities and
 * assumes constant dielectric coefficients within each layer. It
 * computes only the exact instantaneous step term in the FV model.
 * With the outward terminal convention the impulse integral is -q.
 * It cannot predict finite-time conduction or carrier redistribution.
 */
module.exports = {solve, example};
if(require.main===module) console.log(JSON.stringify(example()));
