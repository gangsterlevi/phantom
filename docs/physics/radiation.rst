Radiation hydrodynamics in phantom
=====================================

There are many ways to skin a cat. And so, there are many ways to include the effects of radiation in phantom. 
These are outlined below, in order of increasing complexity.

Adiabatic vs isothermal equations of state
-------------------------------------------
The most basic way to bound the effects of heating and cooling is to compare
simulations with an adiabatic equation of state (ieos=2), where all energy is assumed to be trapped:

    :math:`P = (\gamma-1)\rho u`

and an isothermal equation of state (ieos=1, with code compiled using ISOTHERMAL=yes):

    :math:`P = c_{\rm s}^2 \rho`

where all energy is radiated away.  See :doc:`Equations of state in phantom <eos>`.

The difference between two simulations using the above methods is a measure of the importance of radiative cooling.
Importantly in neither of the above cases is the temperature of the gas actually computed, though one is free to do so.
One can simply interpret the sound speed or internal energy in terms of temperature after the fact
by choosing code units, but the simulations themselves do not care about the units and are scale-free.

For accretion discs using a strictly isothermal equation of state is a bad idea
so we typically prescribe a fixed temperature profile (e.g. T is a prescribed function of radius)
rather than T=const. There are various options for this in phantom, see :doc:`Equations of state in phantom <eos>` and :doc:`Accretion discs </examples/disc>`.
As above, the temperature is *not actually computed*, but rather the *sound speed* is prescribed.

Radiation pressure
-------------------
The next level of sophistication, assuming radiation is perfectly trapped (optically thick), is to include the effect
of radiation pressure using :doc:`the gas+radiation equation of state (ieos=12) <eos>`.
Here, we assume that the internal energy represents the total specific energy, ie. 
the sum of the gas thermal energy and the radiation energy.
More specifically:

   :math:`u = \frac{3}{2} \frac{k_B T}{\mu m_H} + a T^4`

This equation can be solved backwards for temperature, and the resulting temperature used to
compute the pressure:

   :math:`P = \frac{k_b T}{\mu m_H} + \frac13 a T^4` 

See :doc:`documentation for ieos=12 <eos>`. One important difference
compared to the adiabatic vs. isothermal equation of states is that real physical constants
are needed to compute P from u, and so the units of the simulation are no longer arbitrary.

The main effect of radiation pressure is to reduce the effective adiabatic index of the gas.
One can see this because when the gas pressure term dominates, we have

   :math:`P = \frac23 \rho u`

implying :math:`\gamma=5/3`, whereas when the radiation pressure term dominates, we have

   :math:`P = \frac13 \rho u`

implying :math:`\gamma=4/3`.

Ionization and recombination
------------------------------
One level up from this is to also include ionization and recombination using the
:doc:`the gas+rad+rec equation of state (ieos=15) <eos>`, which utilises a similar
approach to the gas+radiation equation of state above but also solves a Saha equation
for Hydrogen and Helium ionization/recombination. One can also achieve similar physics
using the :doc:`tabulated MESA equation of state (ieos=10) <eos>` but with less control over
which ionizations to switch on/off. One also should be careful that the simulation remains
within the density and temperature ranges of the table.

Radiation transport with flux-limited diffusion
-------------------------------------------------
Next level, we can allow the radiation to diffuse. The implicit flux-limited diffusion
scheme implemented in phantom is from Whitehouse & Bate (2004) and Whitehouse, 
Bate and Monaghan (2005). Flux limited diffusion is correct when the gas is optically
thick but makes an approximation to limit the radiation propagation to the speed of
light in optically thin regions, but still treats propagation of radiation as diffusion
in these regions, which does not capture things like shadowing.

In the code this formulation differs by splitting the gas and radiation pressure
into separate contributions. The gas specific internal energy is stored in the vxyzu array,
while the radiation specific internal energy is stored in the rad array.

Hence the total internal energy per unit mass in this case is::

    ui = vxyzu(4,i) + rad(iradxi,i)

Hence in this case **you need to set both the gas and radiation internal energies during
the setup of the simulation**, or when injecting particles.

For ordinary gas-radiation transport without the diffuse ISM dust model,
use ``cv_type=20`` with ``ieos=20`` and ``implicit_radiation=T``. The gas
reservoir includes recombination energy; radiation energy and temperature
remain independent. The fast Whitehouse quartic iteration is used for all
``cv_type`` values. It refreshes the effective conversion ``cv=u/T`` and
opacity, uses fixed half radiation corrections, and masks particles whose
local energy updates fall below ``tol_rad``. There is no temperature-Newton
solve, repeated full-particle convergence verification, or automatic subcycling.
Remove the superseded ``max_substeps_rad`` setting from existing input files.

This restores the earlier convergence behaviour, including accepting the
last iterate with a warning if ``itsmax_rad`` is reached. In particular,
small local updates do not certify the full nonlinear recombination equations
or a small global energy defect. Use the optional budget below to measure
the returned state rather than inferring conservation from iteration counts.

Matching radiation pressure force and work
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
With ``radiation_work_from_force=T`` (the default), implicit radiation work
uses the scalar pressure already present in the SPH momentum equation,
:math:`P_{{\rm rad},i}=\rho_i\xi_i/3`. The force loop stores

.. math::

   w_i = \frac{P_{{\rm rad},i}}{\rho_i^2}
         \sum_j m_j(\boldsymbol v_i-\boldsymbol v_j)\cdot
         \nabla_i W_{ij}(h_i)/\Omega_i.

The radiation equation receives this specific work rate once, as a frozen
source over the next implicit interval. The legacy Eddington-tensor work
term is removed in this mode. Material heating in ``luminosity`` is unchanged;
no radiation work is added to it or to an explicit radiation kick. Compression
heats radiation and expansion cools it, including when the radiation gradient
vanishes. The work uses the actual force-loop density derivative in full
precision, rather than the separately corrected velocity-gradient tensor.

For a closed, simultaneously evaluated particle set, this work satisfies

.. math::

   \sum_i m_i w_i =
   -\sum_i m_i\boldsymbol v_i\cdot\boldsymbol a_i^{\rm rad}.

The pressure force itself is unchanged, including its central pair symmetry.
This identity fixes spatial force/work consistency. Finite-step errors from
mechanical source timing, legacy nonlinear convergence and gravity remain.
The source is frozen, like material mechanical heating: it is not a claim of
an exactly conservative coupled time integrator. Expansion imposes the
pressure-work timescale limit :math:`\Delta t\leq0.5\xi_i/|w_i|` when
:math:`w_i<0` and :math:`\xi_i>0`; this introduces no explicit diffusion limit.

Set ``radiation_work_from_force=F`` only for controlled comparison with the
older tensor prescription :math:`-\xi\boldsymbol f:\nabla\boldsymbol v`.
The diffusion stencil, flux limiter, opacity prescription and matter-radiation
exchange terms are unchanged by the work switch. FLD remains an approximate
transport closure in optically thin regions; scalar pressure force/work
matching does not implement an anisotropic radiation momentum equation.

A new derived dump field, ``rwork``, stores this work rate. It follows particle
sorting and MPI migration with the other radiation properties. Older dumps
and escaped-particle archives remain readable: missing archived ``rwork``
defaults to zero, and the initial force calculation refreshes live values.
Rebuild from clean objects because the radiation-property layout has changed.

Diagnosing energy conservation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
``radiation_diagnostics=T`` writes one ``radiation_budget:`` line per
completed interval, including warned, capped solves, independently of
``iverbose``. It reports time, timestep, substep count (always one), change
in gas plus radiation energy, material work, diffusion, radiation work, signed
equation residual, sum of absolute particle residuals, and an energy normalizer.
All energies are in code units. The final diffusion coefficients are freshly
recomputed on copies for every evolved particle; legacy masks cannot hide
stale-coefficient residuals. No energy correction is applied. This optional
extra traversal is skipped when the default ``radiation_diagnostics=F`` is used.

For a particle define

.. math::

   r_i = m_i\left[(u_i+\xi_i)^{n+1}-(u_i+\xi_i)^n\right]
         - W_{{\rm gas},i}-D_i-W_{{\rm rad},i}.

The signed residual is :math:`R=\sum_i r_i`, and
:math:`B=\sum_i |r_i|` bounds its magnitude without cancellation between
particles. The normalizer sums the larger starting/final reservoir magnitude
for each evolved particle. MPI sums are reduced over all ranks and only the
master prints the result.

For matching stdout and native energy output, run::

    python3 scripts/audit_radiation_energy.py phantom_sim_JOB.out simNN.ev

The statistic :math:`\chi=B/|\Delta E_{\rm accounted}|`, accumulated over
the same interval as the energy measurements, measures how much of the
observed change could directly come from imperfectly solving these thermal
equations. A small :math:`\chi` rules out a large direct algebraic loss in
this operator. It does not bound divergence between nonlinear trajectories,
or establish that work timing or the gravitational potential is conservative.
Native ``.ev`` rounding limits very short comparisons.

Diffusion must be accounted for before interpreting a change as numerical
loss: a boundary or an individually updated active set can have a nonzero
net diffusion contribution. Gas-radiation exchange cancels between the two
reservoirs. Pressure work timing and gravity remain separate parts of the
total energy budget.

After building ``libphantom``, run the focused native checks with::

    python3 scripts/test_recombination_radiation.py

These assert force/work cancellation, zero net radiation force and torque,
single application of radiation work, and ideal-gas transport. The thermal
recombination grid records legacy EOS errors as measurements; it does not
certify those cases against the removed temperature-Newton solver's criteria.
