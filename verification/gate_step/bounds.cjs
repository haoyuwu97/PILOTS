/* Exact feasible range for x-uniform nonnegative coarse profiles, with
 * layer count and optionally its first moment. Extreme points of the
 * feasible simplex section are supported on at most two cells.
 * Reads a JSON array of rows, one per layer and species. Each specifies
 * species, layer ("film"/"bath"), count (ion equivalents), moment
 * (ion equivalents times distance to interface in nm), and valence.
 * weights.json must use the same count normalization for all rows.
 * Uses a continuous count relaxation. Bounds exclude other charges,
 * biases, and changes in hole density. They are not probability intervals.
 *
 * node bounds.cjs weights.json rows.json INTERFACE_NM
 */
function range(pairs,number,first,interfaceZ) {
    const {z_nm:z,pC_per_m_per_positive_ion:q}=pairs;
    if(!Number.isFinite(number) || number<0 || !Number.isFinite(first) || first<0)
        throw Error('Expected nonnegative count and distance moment');
    if(!number){
        if(first)throw Error('Nonzero moment at zero population');
        return {byCount:[0,0],byMoment:[0,0],uniform:0};
    }
    const x=z.map(a=>Math.abs(a-interfaceZ));
    const target=first/number, values=[];
    for(let i=0;i<x.length;i++) for(let j=0;j<i;j++){
        let p=(target-x[i])/(x[j]-x[i]);
        if(p < -1e-12 || p > 1+1e-12)continue;
        p=Math.max(0,Math.min(1,p));
        values.push(number*((1-p)*q[i]+p*q[j]));
    }
    if(!values.length) throw Error('Moment outside support');
    return {byCount:[number*Math.min(...q), number*Math.max(...q)],
            byMoment:[Math.min(...values),Math.max(...values)],
            uniform:number*q.reduce((a,b)=>a+b)/q.length};
}

function bounds(weights,rows,interfaceZ) {
    if(!Number.isFinite(interfaceZ) || !Array.isArray(rows) || !rows.length)
        throw Error('Require interface position and nonempty rows');
    const result={counts:[0,0], film:[0,0], bath:[0,0], both:[0,0]};
    const keys=new Set();
    for(const {species,layer,valence,count,moment} of rows) {
        if(!['film','bath'].includes(layer) || !Number.isInteger(valence) ||
            typeof species!=='string' || !species) throw Error('Invalid species, layer or valence');
        const id=JSON.stringify([species,layer]);
        if(keys.has(id)) throw Error('Duplicate layer and species');
        keys.add(id);
        const v=range(weights[layer],count,moment,interfaceZ);
        for(const mode of Object.keys(result)){
            const limits=(mode===layer || mode==='both') ? v.byMoment : v.byCount;
            const q=limits.map(t=>t*valence);
            result[mode][0]+=Math.min(...q);
            result[mode][1]+=Math.max(...q);
        }
    }
    return result;
}

module.exports={range,bounds};
if(require.main===module) {
    const fs=require("node:fs");
    const read=p=>JSON.parse(fs.readFileSync(p,"utf8"));
    const [weights,rows,z]=process.argv.slice(2);
    console.log(JSON.stringify(bounds(read(weights),read(rows),Number(z))));
}
