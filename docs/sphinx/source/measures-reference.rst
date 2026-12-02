Measures Reference
==================

This page is the **measure quick reference** for the current PILOTS source tree.
It is organized by measure family and should be updated in the same commit as the
corresponding C++ files under ``src/measures/``.

For each measure or family, the page records:

* source file(s)
* required input fields and topology dependencies
* important config keys
* output columns
* physical meaning
* typical use cases

Common conventions
------------------

Static selection and identity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Most time-correlation and displacement measures require:

* a **static** selection (configured by ``group``, ``topo_group`` and ``combine``)
* **identity-consistent** frames, i.e. the same canonical particle ordering across frames

Frame-window controls
~~~~~~~~~~~~~~~~~~~~~

Many measures support:

* ``frame_start`` / ``frame_end``: analysis window in frame index space
* ``remove_drift`` / ``drift_group``: subtract COM drift before evaluating displacements
* ``components``: choose ``xx``, ``yy``, ``zz``, ``xxyy``, ``xxzz``, ``yyzz``, or ``xxyyzz``

Common list-valued parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``q_values``: wave-vector magnitudes
* ``a_values``: overlap cutoff radii
* ``p_values``: Rouse mode indices
* ``waiting_frames`` / ``lag_frames``: explicit waiting-time and lag grids for two-time observables

MSD and single-particle glassy dynamics
---------------------------------------

``src/measures/RegisterMSD.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``msd``
^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional static ``drift_group``

**Outputs**
  lag, time, tensor components, count-pairs, SEM, block statistics

**Physical meaning**
  Mean-squared displacement (or selected Cartesian tensor block) averaged over time origins.

**Typical use**
  Diffusion, caging, subdiffusion, anisotropic transport.

.. math::

   \mathrm{MSD}(t)=\left\langle \frac{1}{N}\sum_i |\mathbf r_i(t_0+t)-\mathbf r_i(t_0)|^2\right\rangle_{t_0}

``src/measures/RegisterAlpha2.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``alpha2``
^^^^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional drift removal; 1D correlator infrastructure

**Outputs**
  lag, time, :math:`\langle r^2\rangle`, :math:`\langle r^4\rangle`, :math:`\alpha_2`, count-pairs, SEM

**Physical meaning**
  Non-Gaussian parameter for self displacements.

**Typical use**
  Detect departure from Gaussian diffusion, caging-to-hopping crossover, dynamic heterogeneity onset.

.. math::

   \alpha_2(t)=\frac{3}{5}\frac{\langle r^4(t)\rangle}{\langle r^2(t)\rangle^2}-1

``src/measures/RegisterScattering.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``self_isf``
^^^^^^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional drift removal; ``q_values``

**Outputs**
  lag, time, q, :math:`F_s(q,t)`, count-pairs, SEM

**Physical meaning**
  Isotropic self intermediate scattering function.

.. math::

   F_s(q,t)=\left\langle\frac{1}{N}\sum_i \frac{\sin(q|\Delta\mathbf r_i|)}{q|\Delta\mathbf r_i|}\right\rangle_{t_0}

``chi4_overlap``
^^^^^^^^^^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional drift removal; ``a_values``

**Outputs**
  lag, time, a, :math:`Q`, :math:`Q^2`, :math:`\chi_4`, count-pairs, SEM

**Physical meaning**
  Four-point susceptibility based on the overlap indicator.

.. math::

   Q_a(t)=\left\langle\frac{1}{N}\sum_i \Theta(a-|\Delta\mathbf r_i|)\right\rangle_{t_0},
   \qquad
   \chi_4(a,t)=N\left[\langle Q_a^2\rangle-\langle Q_a\rangle^2\right]

``chi4_isf``
^^^^^^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional drift removal; ``q_values``

**Outputs**
  lag, time, q, :math:`\overline F_s`, :math:`\overline{F_s^2}`, :math:`\chi_4^{F_s}`

**Physical meaning**
  Four-point susceptibility built from the self ISF amplitude.

.. math::

   \chi_4^{F_s}(q,t)=N\left[\overline{F_s^2}(q,t)-\overline F_s(q,t)^2\right]

``src/measures/RegisterTwoTime.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file implements **aging / two-time observables**. These are needed when the system is not
stationary and the observable depends on both the waiting time :math:`t_w` and the lag :math:`\tau`.

The family uses an explicit waiting-time grid and does **not** collapse over all time origins like a
stationary correlator. Common keys are:

* ``waiting_frames`` or ``waiting_start_frame`` / ``waiting_end_frame`` / ``waiting_stride_frames``
* ``waiting_window_frames``: number of consecutive origins averaged inside each waiting-time bin
* ``origin_stride_frames``: subsampling stride inside the waiting-time bin
* ``lag_frames`` or ``max_lag_frames`` / ``lag_stride_frames``
* finite ``frame_end`` is required; follow mode is intentionally rejected

``msd_tw``
^^^^^^^^^^

**Outputs**
  waiting frame, waiting timestep, waiting time, lag in frames and timesteps, lag time,
  two-time MSD, SEM across origins inside the waiting-time bin, number of origins

.. math::

   \mathrm{MSD}(t_w,\tau)=\left\langle \frac{1}{N}\sum_i
   |\mathbf r_i(t_w+\tau)-\mathbf r_i(t_w)|^2\right\rangle_{t_w\text{-bin}}

``fs_tw``
^^^^^^^^^

**Additional key**
  ``q_values``

**Outputs**
  waiting frame/time, lag frame/time, q, :math:`F_s(q;t_w,\tau)`, SEM, number of origins

.. math::

   F_s(q;t_w,\tau)=\left\langle \frac{1}{N}\sum_i
   \frac{\sin(q|\mathbf r_i(t_w+\tau)-\mathbf r_i(t_w)|)}{q|\mathbf r_i(t_w+\tau)-\mathbf r_i(t_w)|}
   \right\rangle_{t_w\text{-bin}}

``q_tw``
^^^^^^^^

**Additional key**
  ``a_values``

**Outputs**
  waiting frame/time, lag frame/time, a, :math:`Q(t_w,\tau)`, SEM, number of origins

.. math::

   Q_a(t_w,\tau)=\left\langle \frac{1}{N}\sum_i
   \Theta\!\left(a-|\mathbf r_i(t_w+\tau)-\mathbf r_i(t_w)|\right)
   \right\rangle_{t_w\text{-bin}}

``chi4_tw``
^^^^^^^^^^^

**Additional keys**
  ``a_values`` and ``waiting_window_frames >= 2``

**Outputs**
  waiting frame/time, lag frame/time, a, :math:`Q`, :math:`Q^2`, :math:`\chi_4(t_w,\tau)`,
  SEM of :math:`Q`, number of origins in the waiting-time bin

**Physical meaning**
  Waiting-time-resolved fluctuation amplitude of the overlap field.

.. math::

   \chi_4(t_w,\tau)=N\left[\langle Q_a(t_w,\tau)^2\rangle_{t_w\text{-bin}}-
   \langle Q_a(t_w,\tau)\rangle_{t_w\text{-bin}}^2\right]

``waiting_time_scan``
^^^^^^^^^^^^^^^^^^^^^

**Additional key**
  ``observable = msd|fs|q|chi4``

**Meaning**
  Convenience front-end that reuses the same kernels as ``msd_tw``, ``fs_tw``, ``q_tw`` or
  ``chi4_tw`` while keeping a single config style for waiting-time scans.

Polymer dynamics and static chain measures
------------------------------------------

``src/measures/RegisterPolymerDynamics.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``g1``
^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; identity-consistent frames; optional drift removal

.. math::

   g_1(t)=\left\langle\frac{1}{\sum_c N_c}\sum_c\sum_n
   |\mathbf r_{c,n}(t_0+t)-\mathbf r_{c,n}(t_0)|^2\right\rangle_{t_0}

``g2``
^^^^^^

**Additional dependencies**
  chain membership from ``chain_id_field`` or ``mol`` or topology bonds

.. math::

   g_2(t)=\left\langle\frac{1}{\sum_c N_c}\sum_c\sum_n
   |(\mathbf r_{c,n}-\mathbf R_{\mathrm{cm},c})(t_0+t)-
   (\mathbf r_{c,n}-\mathbf R_{\mathrm{cm},c})(t_0)|^2\right\rangle_{t_0}

``g3``
^^^^^^

**Additional dependencies**
  chain membership from ``chain_id_field`` or ``mol`` or topology bonds

.. math::

   g_3(t)=\left\langle\frac{1}{N_{\mathrm{chain}}}\sum_c
   |\mathbf R_{\mathrm{cm},c}(t_0+t)-\mathbf R_{\mathrm{cm},c}(t_0)|^2\right\rangle_{t_0}

``rouse``
^^^^^^^^^

**Additional dependencies**
  chain membership plus linear chain ordering from ``chain_pos_field`` or topology bonds

**Additional key**
  ``p_values``

**Outputs**
  lag, time, mode index, :math:`C_p(t)`, normalized :math:`C_p(t)/C_p(0)`

.. math::

   \mathbf X_{p,c}(t)=\frac{1}{N_c}\sum_{n=0}^{N_c-1}\mathbf r_{c,n}(t)
   \cos\!\left[\frac{p\pi(n+1/2)}{N_c}\right]

   C_p(t)=\left\langle\frac{1}{N_{\mathrm{chain}}}\sum_c
   \mathbf X_{p,c}(t_0+t)\cdot \mathbf X_{p,c}(t_0)\right\rangle_{t_0}

``src/measures/RegisterPolymerStatics.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rg_ree``
^^^^^^^^^^

**Dependencies**
  linear chain ordering from ``chain_pos_field`` or topology bonds

**Outputs**
  frame, time, :math:`\langle R_g^2\rangle`, :math:`\langle R_g\rangle`,
  :math:`\langle R_{ee}^2\rangle`, :math:`\langle R_{ee}\rangle`

.. math::

   R_g^2=\frac{1}{N}\sum_n |\mathbf r_n-\mathbf R_{\mathrm{cm}}|^2,
   \qquad
   R_{ee}^2=|\mathbf r_N-\mathbf r_1|^2

Structure and van Hove family
-----------------------------

``src/measures/RegisterStructure.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rdf``
^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``

**Dependencies**
  static selection; optional second group ``group_b`` / ``topo_group_b`` / ``combine_b``

**Outputs**
  r-bin, shell volume, :math:`g(r)`, cumulative coordination number

.. math::

   g_{AB}(r)=\frac{\langle n_{AB}(r)\rangle}{N_A\rho_B\Delta V(r)},
   \qquad
   \Delta V(r)=\frac{4\pi}{3}(r_{hi}^3-r_{lo}^3)

``static_structure_factor`` / ``sq_static``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. math::

   S(q)=1+\frac{2}{N}\sum_{i<j}\frac{\sin(qr_{ij})}{qr_{ij}}

``dynamic_structure_factor`` / ``coherent_isf``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Outputs**
  lag, time, q, coherent :math:`F(q,t)`, self part :math:`F_s(q,t)`, distinct part :math:`F_d(q,t)`

.. math::

   F(q,t)=\left\langle \frac{1}{N}\sum_i\sum_j j_0\!\left(q|\mathbf r_j(t_0+t)-\mathbf r_i(t_0)|\right)\right\rangle_{t_0}

``van_hove_self`` and ``van_hove_distinct``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Outputs**
  lag, time, radial bin, shell-averaged :math:`G_s(r,t)` or :math:`G_d(r,t)`

.. math::

   G_s(\mathbf r,t)=\frac{1}{N}\left\langle\sum_i
   \delta\!\left(\mathbf r-[\mathbf r_i(t_0+t)-\mathbf r_i(t_0)]\right)\right\rangle_{t_0}

   G_d(\mathbf r,t)=\frac{1}{N}\left\langle\sum_{i\neq j}
   \delta\!\left(\mathbf r-[\mathbf r_j(t_0+t)-\mathbf r_i(t_0)]\right)\right\rangle_{t_0}

Dielectric and orientation / relaxation family
----------------------------------------------

``src/measures/RegisterDielectric.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``bulk_dielectric``
^^^^^^^^^^^^^^^^^^^

**Required fields**
  ``xu``, ``yu``, ``zu``, charge field (default ``q``)

**Dependencies**
  entity grouping from ``entity_id_field`` or ``mol`` or topology bonds; temperature and unit metadata

**Meaning**
  Classic neutral-entity dipole-fluctuation dielectric. Use this when grouped entities are approximately neutral.

**Outputs**
  per-component permittivity and isotropic average

.. math::

   \varepsilon_\alpha = 1 + \frac{\mathrm{Var}(M_\alpha)}{\varepsilon_0 V k_B T},
   \qquad
   \mathbf M=\sum_e \boldsymbol\mu_e

``bulk_fragment_dielectric``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Additional keys**
  ``charge_model = fragment_internal`` (default for this alias), ``entity_reference = geometric|mass``

**Meaning**
  Conduction-blocked charged-mixture dielectric built from fragment-internal dipoles

.. math::

   \boldsymbol\mu_e^{\mathrm{int}} = \sum_{i\in e} q_i \left(\mathbf r_i-\mathbf R_e\right)

This yields a finite, origin-invariant entity-internal polarization even when grouped fragments carry net charge.
It is useful as a charged-mixture **surrogate/background-polarization dielectric**, but should not be confused
with the full zero-frequency static dielectric of a conducting electrolyte.

``slab_dielectric`` / ``layered_dielectric``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Additional keys**
  ``axis`` and ``n_bins``

**Outputs**
  slab coordinate, :math:`\varepsilon_\parallel(z)`, :math:`\varepsilon_\perp(z)` and related susceptibilities

.. math::

   \chi_{\parallel}(z)=\frac{C_{\parallel}(z)}{\varepsilon_0 V_{\mathrm{bin}} k_B T},
   \qquad
   \chi_{\perp}(z)=\frac{C_{\perp}(z)}{\varepsilon_0 V_{\mathrm{bin}} k_B T}

   \varepsilon_{\parallel}(z)=1+\chi_{\parallel}(z),
   \qquad
   \varepsilon_{\perp}(z)=\frac{1}{1-\chi_{\perp}(z)}

``slab_fragment_dielectric`` / ``layered_fragment_dielectric``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Additional keys**
  ``charge_model = fragment_internal`` (default for this alias), ``entity_reference = geometric|mass`` and the slab-workflow keys
  ``slab_align_recenter``, ``halfcell_fold``, ``target_center_frac``, ``anchor_group`` / ``anchor_topo_group`` / ``anchor_combine``.

**Meaning**
  Charged-mixture, fragment-internal layered dielectric. This is the finite, conduction-blocked local dielectric surrogate for systems where grouped entities may carry net charge.

``slab_bg_dielectric`` / ``layered_bg_dielectric``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Additional keys**
  ``species_groups`` (comma-separated static groups to resolve),
  ``background_groups`` (comma-separated subset whose sum defines the background polarization; defaults to ``species_groups``),
  plus the same ``entity_reference`` and slab-workflow keys used by ``slab_fragment_dielectric``.

**Meaning**
  Species-resolved **background-polarization** layered dielectric inspired by local polarization-density fluctuation methods.
  The measure constructs species-resolved fragment-internal polarization fields, sums the requested
  ``background_groups`` into a total background polarization, and outputs both the total background dielectric
  and per-species susceptibility contributions.

**Outputs**
  For each slab bin, one ``TOTAL_BG`` row plus one row per species group. The total row contains
  :math:`\varepsilon_\parallel^{\mathrm{bg}}(z)` and :math:`\varepsilon_\perp^{\mathrm{bg}}(z)`. Species rows contain
  their partial covariances and susceptibility contributions with respect to ``TOTAL_BG``.

.. math::

   \boldsymbol\mu_{e,g}^{\mathrm{int}} = \sum_{i\in e\cap g} q_i \left(\mathbf r_i-\mathbf R_e\right)

   \mathbf M_g = \sum_e \boldsymbol\mu_{e,g}^{\mathrm{int}},
   \qquad
   \mathbf M_{\mathrm{bg}} = \sum_{g\in \mathrm{background}} \mathbf M_g

   \chi_{g,\parallel}^{\mathrm{bg}}(z)=
   \frac{\mathrm{Cov}\!\left(M_{g,\parallel}^{\mathrm{bin}}(z),\,M_{\mathrm{bg},\parallel}\right)}
        {\varepsilon_0 V_{\mathrm{bin}} k_B T}

   \chi_{g,\perp}^{\mathrm{bg}}(z)=
   \frac{\mathrm{Cov}\!\left(M_{g,\perp}^{\mathrm{bin}}(z),\,M_{\mathrm{bg},\perp}\right)}
        {\varepsilon_0 V_{\mathrm{bin}} k_B T}

   \chi_{\mathrm{bg}}(z)=\sum_{g\in \mathrm{background}} \chi_g^{\mathrm{bg}}(z)

The ``TOTAL_BG`` row then reports :math:`\varepsilon_\parallel^{\mathrm{bg}}(z)=1+\chi_{\parallel}^{\mathrm{bg}}(z)`
and :math:`\varepsilon_\perp^{\mathrm{bg}}(z)=1/[1-\chi_{\perp}^{\mathrm{bg}}(z)]`.

``src/measures/RegisterOrientation.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``bond_vector_acf``
^^^^^^^^^^^^^^^^^^^

**Dependencies**
  topology bonds

``segment_reorientation``
^^^^^^^^^^^^^^^^^^^^^^^^^

**Dependencies**
  ordered chains from ``chain_pos_field`` or topology bonds

``ring_normal_acf``
^^^^^^^^^^^^^^^^^^^

**Dependencies**
  ring identifiers via ``ring_id_field``

``dipole_acf`` and ``dielectric_spectrum``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Dependencies**
  entity grouping from ``entity_id_field`` or ``mol`` or topology bonds, plus charge field

**Outputs**
  lag-resolved orientational or dipolar ACFs; for ``dielectric_spectrum`` also frequency-domain spectrum

**Physical meaning**
  Rotational relaxation, segmental reorientation, ring-plane relaxation, dielectric loss.

The common orientational kernel is

.. math::

   C_l(t)=\left\langle P_l[\hat{\mathbf u}(t_0+t)\cdot\hat{\mathbf u}(t_0)]\right\rangle_{t_0}

For the total dipole family,

.. math::

   C_\mu(t)=\langle \mathbf M(t_0+t)\cdot \mathbf M(t_0)\rangle_{t_0}

Transport family
----------------

``src/measures/RegisterTransport.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``current_acf`` / ``conductivity_gk``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Required fields**
  charge field and a vector field triplet (for example ``vx``, ``vy``, ``vz``)

**Outputs**
  lag, time, current ACF tensor block, and Green--Kubo running conductivity

.. math::

   \mathbf J(t)=\sum_i q_i\mathbf v_i(t),
   \qquad
   \sigma_{\alpha\alpha}^{\mathrm{GK}}(t)=\frac{1}{V k_B T}\int_0^t C_{\alpha\alpha}(\tau)\,d\tau

Finite-lag charge displacement
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Use ``charge_displacement`` to test how much different particles' motion
contributes to a selected group's charge displacement. For each pair of
frames, PILOTS forms the displacement of each atom in unwrapped coordinates.
It averages the following sums over the contributing time origins:

.. math::

   M_{\alpha}(\tau) &= \left\langle\left(\sum_i q_i\,\Delta r_{i\alpha}\right)^2\right\rangle,\\
   S_{\alpha}(\tau) &= \left\langle\sum_i q_i^2\,(\Delta r_{i\alpha})^2\right\rangle.

The ``m_*`` and ``self_*`` columns contain these collective and single-particle
sums. Their totals sum the requested Cartesian components. The signed
``distinct_total = m_total - self_total`` includes all cross terms within the
selection, including pairs of the same species. A negative value means those
cross terms reduce the squared charge displacement at that lag.

.. code-block:: ini

   [measure.salt_motion]
   type = charge_displacement
   group = salt
   correlator = exact
   lag_axis = timestep
   frame_end = 9
   output = salt_motion.dat

Define a static group named ``salt`` in the configuration. The analyzer
requires stable atom identities, unwrapped positions and a finite charge
(``q_field = q`` by default) that stays fixed for each selected atom.
The moments have units of charge squared times length squared. For example,
charges in elementary charge units and positions in angstroms give
:math:`e^2\,\mathrm{\AA}^2`. Each selected atom contributes to the sum
regardless of the group size. The method uses the exact correlator and a
bounded frame window. Memory for displacement history grows with the window
length and the number of selected atoms. Native LAMMPS runs can checkpoint
this history together with MSD. See :doc:`checkpoint-follow`.

Use ``count_pairs`` and the minimum and maximum step differences to see the
sampling support for each lag. Pairs can share frames and the same trajectory
parent. Inferring bulk conductivity also requires appropriate carrier
coverage, normalization and a supported long-time transport regime. The
finite-lag output can be used without specifying temperature or volume.

``conductivity_einstein`` / ``ionic_conductivity_einstein`` / ``charge_msd``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. math::

   \mathbf M(t;t_0)=\sum_i q_i[\mathbf r_i(t_0+t)-\mathbf r_i(t_0)]

   \sigma_E(t)=\frac{1}{6Vk_B T t}\left\langle|\mathbf M(t;t_0)|^2\right\rangle_{t_0}

``site_hop_stats`` / ``hop_stats``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Required field**
  discrete ``site_field``

**Outputs**
  committed transition counts, dwell-time statistics, hop rates

**Physical meaning**
  State-to-state hopping statistics with persistence filtering.

``src/measures/RegisterTransportSpecies.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``species_msd``
^^^^^^^^^^^^^^^

**Required field**
  integer-like ``species_field``

.. math::

   MSD^{(a)}_{\alpha\beta}(t)=\left\langle\frac{1}{N_a}\sum_{i\in a}
   \Delta r_{i,\alpha}(t;t_0)\Delta r_{i,\beta}(t;t_0)\right\rangle_{t_0}

``diffusion_tensor``
^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Einstein-form diffusion tensor inferred from the species-resolved MSD tensor.

``vacf``
^^^^^^^^

**Required fields**
  species field plus vector field triplet

.. math::

   C^{(a)}_{\alpha\beta}(t)=\left\langle\frac{1}{N_a}\sum_{i\in a}
   v_{i,\alpha}(t_0+t)v_{i,\beta}(t_0)\right\rangle_{t_0}

``species_current_corr``
^^^^^^^^^^^^^^^^^^^^^^^^

.. math::

   J_a^\alpha(t)=\sum_{i\in a} q_i v_i^\alpha(t),
   \qquad
   C^{ab}_{\alpha\beta}(t)=\langle J_a^\alpha(t_0+t)J_b^\beta(t_0)\rangle_{t_0}

``onsager_transport``
^^^^^^^^^^^^^^^^^^^^^

.. math::

   M_a^\alpha(t;t_0)=\sum_{i\in a} q_i\Delta r_{i,\alpha}(t;t_0)

   L_{ab}^{\alpha\beta}(t)=\frac{\langle M_a^\alpha M_b^\beta\rangle_{t_0}}{2Vk_B T t}

``transference_number``
^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Transport-number-like quantity constructed from the Einstein-form Onsager matrix block sums.
  The value is reference-frame dependent and should be interpreted together with the selected
  drift-removal / frame convention.

Profiles, coordination, and box statistics
------------------------------------------

``src/measures/RegisterOMIEC.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Even though this file was introduced for OMIEC-oriented workflows, the retained measures are all
**general soft-matter statistics**.

``profile1d``
^^^^^^^^^^^^^

**Modes**
  ``number``, ``charge``, ``mass``

**Important config keys**
  ``axis``, ``n_bins``, ``mode``, and, for slab workflows,
  ``slab_align_recenter``, ``halfcell_fold``, ``target_center_frac``, and
  optional ``anchor_group`` / ``anchor_topo_group`` / ``anchor_combine``.

**Outputs**
  1D bin center, average weight, density in the analysis coordinate. When slab
  alignment or half-cell folding is enabled, the coordinate reported in the text
  output is the transformed slab coordinate rather than the raw box axis.

``coordination``
^^^^^^^^^^^^^^^^

.. math::

   CN_i=\sum_{j\in B,\ j\ne i} \mathbf{1}\{r_{ij}\le r_{\rm cut}\},\quad i\in A.

These are directed counts of neighboring atoms using the minimum-image
distance. If both atoms belong to both groups, each counts the other.
Two nearby atoms of the same molecule count twice. Bonds and molecule IDs
do not filter the pairs. The cutoff alone defines a contact.

**Outputs**
  The default ``output_mode = summary`` keeps the per-frame table.
  ``std_cn`` describes the population spread across centers in the
  frame. ``bound_fraction`` is the fraction with at least one neighbor.
  Neither value measures time uncertainty or a binding lifetime.

  With ``output_mode = per_center``, PILOTS streams integer counts,
  including zeros, to a temporary table and publishes it at completion.
  The columns are ``frame timestep time atom_id cn``. This mode requires
  offline input, stable positive atom IDs and static selections. Mapped
  beads, dynamic selections, live follow and checkpoint recovery are
  unsupported. The implementation compares all A–B pairs per frame.
  Keep A small when using a large B.

**Example**
  Add these entries to a metadata-aware run whose declared species
  include ``cation`` and ``solvent``. For both metadata-aware readers,
  the analysis length unit is angstrom, including when the portable
  source uses nanometers. The example cutoff is illustrative.

.. code-block:: ini

   [groups]
   ions = species:cation
   sites = species:solvent

   [measure.ion_contacts]
   type = coordination
   group = ions
   group_b = sites
   r_cut = 3.5
   output_mode = per_center

Use ``general.expected_frame_count`` to verify completeness.
For two neighbor groups, use two instances with the same centers.
Join their rows by timestep and atom ID within the same source,
model and protocol. Preserve both keys as integers. Frame means
alone lose the pairing needed for conditional neighbor counts.

``residence_acf``
^^^^^^^^^^^^^^^^^

.. math::

   h_{ij}(t)=\Theta(r_{\mathrm{cut}}-r_{ij}(t)),
   \qquad
   C_{\mathrm{res}}(t)=\left\langle\frac{\sum_{ij}h_{ij}(t_0)h_{ij}(t_0+t)}{\sum_{ij}h_{ij}(t_0)}\right\rangle_{t_0}

``box_stats`` / ``swelling_stats``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Outputs**
  frame, time, box lengths, box volume, and ratios relative to the first analyzed frame


Insertion and slab-kernel calibration family
--------------------------------------------

``projected_accessibility``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Estimate the fraction of a three-dimensional column accessible to a point
probe. Each trial is uniform in the two selected fractional bin intervals
and along the full remaining box direction. If the minimum periodic distance
to **any** selected atom center is strictly less than ``cutoff``, the point
is blocked. The threshold is the full exclusion distance in angstroms.
There are no implicit atomic radii, force-field parameters or solvent terms.

Use ``lammps_metadata_v1`` or ``pilots_frames_v1`` with a fixed orthogonal
box and periodic boundaries on all axes. The reader normalizes positions
to angstroms. Supply a static group with verified membership. For example,
if molecules 1 and 2 form the obstacle, add their selection and the
following measure to the configuration.

.. code-block:: ini

   [groups]
   obstacle = mol:1,2

   [measure.access]
   type = projected_accessibility
   group = obstacle
   axis_u = x
   axis_v = z
   n_u_bins = 4
   n_v_bins = 8
   cutoff = 2.0
   samples_per_cell = 128
   seed = 1023
   output = access.dat

For each frame the output contains one row per cell with integer columns
``timestep u_bin v_bin n_access n_trials``. The fraction is
``n_access / n_trials``. The time support is the sequence of recorded
steps. Optional ``frame_start`` and ``frame_end`` use zero-based inclusive
indices. Each window uses the same points if the geometry, grid, axes,
trial count and seed match. This common sampling makes paired changes
measurable. Use additional seeds to estimate numerical integration error.
Repeated queries across time do not represent independent trajectories.

For large outputs, iterate through the indexed text file using Python.
Parsing integer fields directly preserves long timestep indices.

.. code-block:: python

   from pathlib import Path
   from pilotsio import PilotsResults

   results = PilotsResults(Path("results"))
   with results.dataset_path("access").open() as rows:
       for line in rows:
           if line.startswith("#"):
               continue
           step, u, v, accessible, total = map(int, line.split())
           fraction = accessible / total

For a specified finite penalty :math:`b=\beta U` in the blocked region
and zero elsewhere, the estimated dimensionless insertion cost is
:math:`-\log[h+(1-h)\exp(-b)]`. To pool equal-weight frames, average
the accessible fractions before applying this formula. Averaging the
frame costs estimates a different observable. This geometric measure
alone supplies no ion free energy or statistical confidence interval.

The measure streams counts into a temporary file and commits the output
on finalization. An explicitly requested end frame must exist. Check the
run exit status and expected frame count before use. Use distinct output
paths for concurrent measures. Tilted cells, slab transforms, dynamic
selections, follow mode and checkpoint recovery are unsupported.

``src/measures/RegisterInsertionProfiles.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These measures share the same slab-analysis transform used by ``profile1d``:

* ``slab_align_recenter`` recenters a slab-like anchor selection to ``target_center_frac``
  using a circular mean in fractional coordinate space.
* ``halfcell_fold`` folds a periodic electrolyte / OMIEC / electrolyte cell into a single
  reservoir-to-slab half-cell.

**Frame statistics and missing values**

For the three insertion profiles below, point estimates pool the counts and
Boltzmann weights in each bin across frames before taking ratios and logs.
If reservoir normalization is on, the reference is a mean of the corresponding
pooled bin factors in the reservoir. The conditional reference excludes bins
without accessible trials. With normalization off, each reference is one.

Each ``*_sem`` column uses the corresponding observable in each of the
:math:`M` analyzed frames, with each frame's own reservoir reference.
PILOTS updates the mean and sum of squared deviations online and reports

.. math::

   \mathrm{SEM}_{\rm frame} =
   \sqrt{\frac{\sum_{t=1}^M (x_t-\bar x)^2}{M(M-1)}}.

This calculation uses equal frame weights. It makes no correction for time
correlation or drift and does not propagate uncertainty through a pooled ratio
or log. For that inference, use joint time blocks spanning the sample and
reference bins, and recompute the pooled estimator in each resample. Repeated
spatial grid points provide no additional independent histories.

* A fully blocked bin has zero accessibility and total factor. With a positive
  reference, the zero relative factors count toward their frame SEMs. Their
  negative logs are positive infinity on the sampled grid. The conditional
  factor is undefined when no trial is accessible.
* Undefined quantities use NaN. This includes ratios to a zero or invalid
  reference, their logs, and disabled refinement diagnostics.
* An SEM is NaN for fewer than two frames, a nonfinite point estimate, or a
  nonfinite observable in any frame. A finite pooled log can have a NaN SEM.
  A zero SEM for a constant finite series gives no guarantee of convergence.

The output columns retain their names and order. Older builds omitted some
zero factors and wrote zero for insufficient support. Recompute affected
profiles from the trajectory. Pooled counts alone cannot recover frame SEMs.

``accessibility_profile`` / ``probe_accessibility_profile``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Probe-radius-dependent accessible-volume fraction profile :math:`h(z; r_p)` from hard-core
  insertion geometry.

.. math::

   h(z; r_p)=\left\langle \frac{N_{\mathrm{accessible}}(z; r_p)}{N_{\mathrm{trial}}(z)}\right\rangle

**Important config keys**
  ``probe_radius``, ``radius_field`` or ``occluder_radius``, ``samples_plane``,
  ``samples_axis``, ``convergence_refine_factor``, slab transform keys, and
  reservoir-window keys ``reservoir_lo_frac`` / ``reservoir_hi_frac`` with optional
  right-window counterparts.

**Outputs**
  Absolute accessibility, SEM across analyzed frames, reservoir-normalized
  accessibility, :math:`-\ln[h(z)/h_{\mathrm{res}}]`, and coarse-versus-refined voxel
  convergence diagnostics.

``widom_profile``
^^^^^^^^^^^^^^^^^

**Meaning**
  Total charge-off Widom insertion profile using the configured soft backend.

.. math::

   \mu^{\mathrm{ex}}_{0}(z)=-\beta^{-1}\ln\left\langle e^{-\beta \Delta U_0}\right\rangle_z

**Important config keys**
  All accessibility keys plus ``beta`` and ``energy_model``. The current public
  backend supports ``none`` and full ``lj126`` pair energies, with optional
  ``sigma_field`` / ``epsilon_field`` or constant probe/occluder LJ parameters.

``conditional_widom_profile``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Decomposition into hard accessibility and conditional charge-off
  insertion over the accessible region.

.. math::

   \mu_{\mathrm{hard}}(z)=-\beta^{-1}\ln h(z)

.. math::

   \mu_{\mathrm{cond}}(z)=-\beta^{-1}\ln\left\langle e^{-\beta \Delta U_0}\right\rangle_{z,\mathrm{accessible}}

.. math::

   \mu_{\mathrm{full}}(z)=\mu_{\mathrm{hard}}(z)+\mu_{\mathrm{cond}}(z)

**Outputs**
  Reservoir-referenced hard, conditional, and full charge-off insertion factors;
  corresponding free-energy profiles; SEM estimates from the per-frame distribution;
  and a conditional/full identity residual for audit. The identity above
  applies to absolute factors. Separately averaged reservoir factors need
  not obey it. The residual uses the absolute local factors only.
  Use a finite positive inverse energy for ``beta``. The accessibility
  profile's ``minus_log_h_rel`` is dimensionless.

Anisotropy, geometry, dynamic heterogeneity, and local structure
----------------------------------------------------------------

``src/measures/RegisterAnisotropy.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``directional_msd``
^^^^^^^^^^^^^^^^^^^

.. math::

   MSD_{\alpha\beta}(t)=\left\langle\frac{1}{N}\sum_i
   \Delta r_{i,\alpha}(t;t_0)\Delta r_{i,\beta}(t;t_0)\right\rangle_{t_0}

``directional_isf``
^^^^^^^^^^^^^^^^^^^

.. math::

   F_{s,\alpha}(q,t)=\left\langle\frac{1}{N}\sum_i \cos[q\,\Delta r_{i,\alpha}(t;t_0)]\right\rangle_{t_0}

``slab_rdf``
^^^^^^^^^^^^

**Meaning**
  Slab-resolved radial structure using a global density normalization.

``cylindrical_profile`` / ``2d_map`` / ``interface_excess``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Direction-resolved density / weight maps and Gibbs-style interfacial excess estimates.

**Signed volume charge in a time window**

Given periodic coordinates and a per-atom charge column, add the following
section to the trajectory configuration. A second instance with a distinct
output name can collect a different selection or window during the same pass.

.. code-block:: ini

   [measure.first_map]
   type = 2d_map
   group = all
   mode = charge
   charge_field = q
   axis_u = x
   axis_v = z
   n_u_bins = 6
   n_v_bins = 28
   frame_start = 0
   frame_end = 4
   output = first_map.dat

Frame indices start at zero and both endpoints are included. The default
end index of -1 means through the end of the input. The descriptor in
``results.json`` records the requested range and projection. The text header
gives the first and last contributing timesteps, and ``n_frames`` gives the
observed count. With no contributing frames the endpoints read ``N/A`` and
both means are NaN. Older builds wrote zero for an empty map. Check for a
successful run, the expected count and the time support before use.

For an unfolded map, each cell covers two fractional-coordinate intervals and
the entire third lattice direction. Wrapping is periodic on all three axes.
On a tilted cell the axes label fractional coordinates in the lattice basis.
When recentering or folding is enabled, the slab axis must be one of the two
plotted axes. Folding combines both halves and loses their separate locations.

For an untransformed orthogonal direction, binning now reduces the Cartesian
offset modulo the box length before scaling to the grid. This corrects
roundoff at internal bin edges after periodic crossings. Atoms exactly on an
internal edge belong to the higher bin. This can change individual cells
relative to older outputs while leaving the total unchanged. Accuracy is
limited by the precision of the supplied coordinates and their unwrapping.

With cell charge :math:`Q_{ct}=\sum_{i\in c(t)}q_{it}`, box volume
:math:`V_t` and :math:`B=n_u n_v` cells, the returned quantities are

.. math::

   \mathrm{mean\_weight}_c = \frac{1}{F}\sum_t Q_{ct},
   \qquad
   \mathrm{mean\_density}_c = \frac{1}{F}\sum_t \frac{B Q_{ct}}{V_t}.

Each saved frame has equal weight, even on an irregular timeline. Summing
``mean_weight`` over the grid gives the mean total selected charge. With a
changing box, integrate each instantaneous density using its own cell volume.
Charges retain both signs and can differ within a type. Units follow the
configured charge field and the reader's length unit. For elementary charges
and angstroms, multiply ``mean_density`` by 1000 to obtain e/nm³.

Use a static selection and check which particles it includes before coupling
the field to a continuum model. An all-atom map includes any explicit solvent
and mobile ions. Neighboring cells and adjacent windows can be correlated.
The map supplies neither a confidence interval nor checkpoint state.

``src/measures/RegisterHeterogeneity.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``g4_rt``, ``s4_qt``, ``xi4_t``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Spatial amplitude and length-scale measures of dynamic heterogeneity.

.. math::

   S_4(q,t)\approx \frac{S_4(0,t)}{1+[q\xi_4(t)]^2}

``string_motion`` / ``string_length_dist`` / ``mobile_cluster``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Cooperative motion diagnostics based on mobile-particle connectivity in real space or exchange space.

``excitation_map`` / ``facilitation_acf``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Per-particle excitation propensity and facilitation diagnostics.

``src/measures/RegisterLocalStructure.cpp``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``q4_q6_w6``
^^^^^^^^^^^^

**Outputs**
  summary statistics and optional per-particle values for bond-orientational order invariants

.. math::

   q_l(i)=\sqrt{\frac{4\pi}{2l+1}\sum_{m=-l}^l |q_{lm}(i)|^2}

``locally_favored_structure``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Meaning**
  Threshold-based classifier over :math:`q_4`, :math:`q_6`, :math:`\hat w_6`, and coordination number.

``voronoi_volume``
^^^^^^^^^^^^^^^^^^

**Meaning**
  Statistics over an externally supplied Voronoi-volume field.

``free_volume``
^^^^^^^^^^^^^^^

.. math::

   v_i^{\mathrm{free}}=V_i^{\mathrm{Vor}}-v_i^{\mathrm{excl}}

``softness_proxy``
^^^^^^^^^^^^^^^^^^

**Meaning**
  Transparent linear proxy built from local structural descriptors; not a hidden ML model.

Implementation notes for maintainers
------------------------------------

* Each measure family lives in one ``src/measures/*.cpp`` translation unit and registers itself at the bottom.
* If a new measure shares geometry, chain-ordering, entity-grouping, or integer-field logic, extend
  ``src/measures/MeasureCommon.hpp`` rather than duplicating helpers.
* Two-time / aging observables should stay separate from the stationary correlator path, because their
  output is a waiting-time/lag grid rather than a one-dimensional lag-average.
