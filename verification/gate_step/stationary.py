"""Steady two-dimensional Poisson and drift-diffusion reference with blocking ion boundaries."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import exprel

from device import AV, F, VT, Device, p0, stock


class BiasDevice(Device):
    """Apply the drain bias consistently to electrostatics and the hole reservoir."""

    def __init__(self, n, w, drain_mV, n_film=None, *, fixed_charge_mol_m3=None, nz=None, length_nm=60.):
        super().__init__(n, w, n_film, nz=nz, length_nm=length_nm)
        self.fixed_charge_mol_m3 = None
        if fixed_charge_mol_m3 is not None:
            charge = np.asarray(fixed_charge_mol_m3)
            if charge.shape != (self.nz, self.nx) or charge.dtype.kind not in "fiu" or not np.isfinite(charge).all():
                raise ValueError("Fixed excess charge must be a finite (z, x) matrix in mol of elementary charges/m³.")
            self.fixed_charge_mol_m3 = charge.astype(float, copy=True)
            self.fixed_charge_mol_m3.flags.writeable = False
        self.drain_mV = float(drain_mV)
        if not np.isfinite(self.drain_mV):
            raise ValueError("The drain potential must be finite.")
        contacts = self.hole_contacts
        self.bc[-contacts:] = np.where(self.ind[:contacts] == 1, self.drain_mV * .001 / VT, 0.)

    def setgate(self, gate):
        if not np.isfinite(gate):
            raise ValueError("The gate potential must be finite.")
        self.V = np.array([0., self.drain_mV * .001, gate * .001]) / VT
        self.rhs = np.bincount(self.contact, self.gc * self.V[self.ind], minlength=self.N)
        self.rhs[:self.H] -= self.scale * p0
        if self.fixed_charge_mol_m3 is not None:
            self.rhs += self.scale * self.fixed_charge_mol_m3.ravel()

    def read(self, y, gate, q0=None):
        values = super().read(y, gate, q0)
        if q0 is not None and self.fixed_charge_mol_m3 is not None:
            mobile = y[:self.N].sum() - y[self.N:2*self.N].sum() + (y[2*self.N:-2] - p0).sum()
            charge = (mobile + self.fixed_charge_mol_m3.sum()) * self.vol * F * 1.e-6
            values['gauss_pCm'] = abs(charge + values['Qs'] + values['Qd'] + values['Qg'])
        return values


def solve(n, w, drain, gate, stock_multiplier=1., n_film=None, *, species_mean_mol_m3=None, fixed_charge_mol_m3=None, nz=None, length_nm=60.):
    """Solve for one grid, common film offset (kBT), and drain/gate potentials (mV).

    Set the two independently conserved device-wide molar means (Na, Cl)
    with species_mean_mol_m3. A missing species may have zero inventory.
    The default uses one legacy stock multiplier for both species.
    fixed_charge_mol_m3 adds a signed, immobile (z, x) source in mol of
    elementary charges/m³, on top of the standard −p0 film background.
    length_nm is the source-to-drain distance, in nm (default 60).
    n is the number of x cells. nz gives the depth row count (default n).
    n_film chooses the number of film rows within the depth mesh.
    Returns the configured device, stationary state, observables and fields.
    The state sets the two cumulative charge counters to zero.
    """
    if species_mean_mol_m3 is None:
        if not np.isscalar(stock_multiplier) or not np.isfinite(stock_multiplier) or stock_multiplier <= 0:
            raise ValueError("Mean ionic inventory must be positive and finite.")
        mean_stock = np.full(2, stock * stock_multiplier)
    else:
        if stock_multiplier != 1.:
            raise ValueError("Choose explicit species means or the legacy multiplier.")
        supplied = np.asarray(species_mean_mol_m3)
        if supplied.shape != (2,) or supplied.dtype.kind not in "fiu":
            raise ValueError("Supply Na and Cl means in mol/m³.")
        mean_stock = supplied.astype(float)
    if not np.isfinite(mean_stock).all() or (mean_stock < 0).any():
        raise ValueError("Species means must be finite and nonnegative.")
    occupied = mean_stock > 0
    normalizer = np.where(occupied, mean_stock, 1.)

    device = BiasDevice(n, w, drain, n_film, fixed_charge_mol_m3=fixed_charge_mol_m3, nz=nz, length_nm=length_nm)
    device.setgate(gate)
    cells, film = device.N, device.H
    hole_faces = slice(2 * device.i, None)
    left = device.l[hole_faces] - 2 * cells
    right = device.r[hole_faces] - 2 * cells
    rows = np.arange(left.size)
    interior = right < film
    divergence = device.div[2 * cells:2 * cells + film, hole_faces]
    distribute_holes = sparse.eye(cells, film, format="csr")
    offset = np.r_[np.full(film, w), np.zeros(cells - film)]
    poisson_scale = max(device.P.diagonal().max(), 1.)
    gf = device.gf[hole_faces]
    potential_difference = device.T[hole_faces]

    def evaluate(state, derivatives=False):
        phi = state[:cells]
        holes = state[cells:cells + film]
        mu = state[-2:]
        sodium = mean_stock[0] * np.exp(mu[0] - offset - phi)
        chloride = mean_stock[1] * np.exp(mu[1] - offset + phi)
        eta = potential_difference @ phi + device.bc[hole_faces]
        bernoulli = 1 / exprel(eta)
        p_left = holes[left]
        p_right = np.r_[holes, p0][np.where(interior, right, film)]
        flux = gf * ((p_left - p_right) * bernoulli - p_right * eta)
        charge = sodium - chloride + distribute_holes @ holes
        poisson = (device.P @ phi - device.rhs - device.scale * charge) / poisson_scale
        means = np.array([sodium.mean(), chloride.mean()])
        inventory = np.where(occupied, means / normalizer - 1., mu)
        residual = np.r_[poisson, divergence @ flux, inventory]
        if not derivatives:
            return residual, sodium, chloride

        # For small face voltages, evaluate the Bernoulli derivative by its series.
        small = np.abs(eta) < 1.e-4
        slope = np.where(small, -.5 + eta / 6 - eta**3 / 180,
                         bernoulli * (1 - bernoulli - eta) / np.where(small, 1., eta))
        df_phi = sparse.diags(gf * ((p_left - p_right) * slope - p_right)) @ potential_difference
        df_holes = sparse.csr_matrix(
            (np.r_[gf * bernoulli, (-gf * (bernoulli + eta))[interior]],
             (np.r_[rows, rows[interior]], np.r_[left, right[interior]])),
            shape=(len(left), film))
        dpo_phi = (device.P + sparse.diags(device.scale * (sodium + chloride))) / poisson_scale
        dpo_holes = -device.scale * distribute_holes / poisson_scale
        dpo_mu = sparse.csr_matrix(device.scale * np.column_stack((-sodium, chloride)) / poisson_scale)
        dinv_phi = sparse.csr_matrix(np.vstack((-sodium, chloride)) / (normalizer[:, None] * cells))
        dinv_mu = sparse.diags(np.where(occupied, means / normalizer, 1.))
        jacobian = sparse.bmat([
            [dpo_phi, dpo_holes, dpo_mu],
            [divergence @ df_phi, divergence @ df_holes, sparse.csr_matrix((film, 2))],
            [dinv_phi, sparse.csr_matrix((2, film)), dinv_mu],
        ], format="csc")
        return residual, jacobian

    # The Laplace field and its two inventory-normalizing multipliers set the initial iterate.
    phi = device.lu.solve(np.bincount(device.contact, device.gc * device.V[device.ind], minlength=cells))
    state = np.r_[phi, np.full(film, p0),
                  -np.log(np.exp(-phi - offset).mean()), -np.log(np.exp(phi - offset).mean())]
    hole_rows = slice(cells, cells + film)
    for iteration in range(35):
        residual, jacobian = evaluate(state, derivatives=True)
        error = np.max(abs(residual))
        if error < 2.e-12:
            break
        step = spsolve(jacobian, -residual)
        for halving in range(24):
            update = step / (2**halving)
            trial = state + update
            # Apply the Newton direction in log concentration. Its tangent is
            # the same as the assembled hole-density Jacobian at this iterate.
            # Strong ionic excess otherwise drives an intermediate hole density
            # to zero even when the positive stationary solution is regular.
            with np.errstate(over="ignore", under="ignore"):
                trial[hole_rows] = state[hole_rows] * np.exp(update[hole_rows] / state[hole_rows])
            if not np.isfinite(trial).all() or np.min(trial[hole_rows]) <= 0:
                continue
            if np.max(abs(evaluate(trial)[0])) < error:
                state = trial
                break
        else:
            raise RuntimeError("Stationary Newton line search failed.")
    else:
        raise RuntimeError("Stationary Newton iteration limit reached.")

    residual, sodium, chloride = evaluate(state)
    holes = state[cells:cells + film]
    y = np.r_[sodium, chloride, holes, 0., 0.]
    recovered_phi, flux = device.flux(y)
    fields = device.fields(y, gate)
    ionic_flux = np.concatenate([fields[k].ravel() for k in ("Na_Jx", "Na_Jz", "Cl_Jx", "Cl_Jz")])
    currents = device.net @ flux * 1000
    rate = device.div @ flux
    charge = device.read(y, gate)
    drain_face_current = fields["jex"][:, -1].sum() * device.dz * 1.e-3
    obs = dict(
        n=n, nz=device.nz, W_kBT=w, vg_mV=gate, vd_mV=drain, iterations=iteration,
        max_residual=max(abs(residual)), max_species_rate_mol_m3_ns=max(abs(rate[:-2])),
        poisson_V_consistency=VT * max(abs(state[:cells] - recovered_phi)),
        max_ionic_flux_mol_m2_s=max(abs(ionic_flux)),
        inventory_mol_m3=max(abs(np.array([sodium.mean(), chloride.mean()]) - mean_stock)),
        terminal_sum_uA_m=abs(currents.sum()), drain_integration_uA_m=abs(drain_face_current - currents[1]),
        ID_uA_m=drain_face_current, IS_uA_m=currents[0], Qg_pC_m=charge[2], Qd_pC_m=charge[1],
        Qs_pC_m=charge[0], IG_steady_A_m=0., pmean_mol_m3=holes.mean(),
        Na_film_1e9_m=sodium[:film].sum() * AV * device.vol * 1.e-27,
        Cl_film_1e9_m=chloride[:film].sum() * AV * device.vol * 1.e-27,
        na_mu_over_kT=state[-2] if occupied[0] else None,
        cl_mu_over_kT=state[-1] if occupied[1] else None,
    )
    limits = {"terminal_sum_uA_m": 1.e-5, "max_ionic_flux_mol_m2_s": 1.e-8,
              "inventory_mol_m3": 1.e-9, "max_species_rate_mol_m3_ns": 1.e-8}
    for key, limit in limits.items():
        if not obs[key] < limit:
            raise RuntimeError(f"Stationary balance exceeds tolerance for {key}.")
    return device, y, obs, fields
