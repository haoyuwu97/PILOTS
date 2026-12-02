/* Charge transfer from x-uniform MD populations into a linear Poisson
 * solution. Run node weights.cjs GRID MEAN_MOL_M3 TOTAL_COUNT for the
 * example geometry. No trajectory data or material parameters are required
 * by the step kernel. Supply counts and concentrations only at application.
 */
const {solve}=require("./step.cjs");
const FARADAY = 6.02214076e23 * 1.602176634e-19;

function weights(g, meanMolM3, inventory) {
  if (!g.map || !g.mV) throw Error("Request the field at nonzero voltage");
  if (!Number.isFinite(meanMolM3) || meanMolM3 < 0 ||
      !Number.isFinite(inventory) || inventory <= 0)
    throw Error("Specify mean_mol_m3 and total particle count for one species");
  // Electrode charge from unit positive valence per equivalent particle.
  const pc = FARADAY * meanMolM3 * g.L * (g.tf+g.tb) * 1e-6 / inventory;
  const q = g.map.map(row=> -pc*row.reduce((a,b)=>a+b)/(g.n*g.mV));
  const M=g.n/2;
  const span=v=>Math.max(...v)-Math.min(...v);
  function layer(vals,z0,thickness) {
    const slope=(vals[M-1]-vals[0])/(M-1);
    const residual=vals.map((x,i)=>x-vals[0]-slope*i);
    return {
      z_nm:vals.map((_,i)=>z0+(i+.5)*thickness/M),
      pC_per_m_per_positive_ion:vals,
      max_per_count:span(vals),
      max_per_count_at_fixed_mean_depth:span(residual)
    };
  }
  return {film:layer(q.slice(0,M),0,g.tf),bath:layer(q.slice(M),g.tf,g.tb)};
}

module.exports = {weights};
if(require.main===module) {
  const [n,c,i] = process.argv.slice(2).map(Number);
  const g=solve(n,60,12,12,30,70,80,true);
  console.log(JSON.stringify(weights(g,c,i)));
}
