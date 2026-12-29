"""Not every proHPSE that lands on SDC1 is processed: some comes back off.

R-HSA-9941078, "proHPSE dissociates from HS(6)-SDC1", in HS-GAG
degradation, with SDC1 (P18827) as the input. The complex that comes apart
is the one l09_prohpse builds.

What this adds. l09_prohpse captures external proHPSE on surface SDC1 with
TailBinding and never lets it go, so every captured molecule is committed:
it recruits syntenin, is delivered to the lysosome and is matured by
cathepsin L. With no off-step there is nothing for the forward route to
win against, and the fraction of surface-captured proHPSE that is actually
processed is fixed at one by the structure of the model rather than by any
rate. This writes the off-step, so capture becomes reversible and delivery
competes with release.

What another component sees, in two places. The released proenzyme returns
to l09_prohpse's external pool and can be captured again, and the released
receptor returns to the surface SDC1 pool of l12_sdc1_mvb, where it is the
same molecule that l05_sdc1_fgf2, l06_sdc1_thbs1 and l06_sdc1_itgb4 bind
and that MVB sorting consumes: holding proHPSE on SDC1 occupies receptor
those routes would otherwise use, and letting it go returns it. Downstream
of the complex, raising the off-rate lowers the syntenin-adapted form,
and with it lysosomal delivery, cathepsin L maturation and therefore the
mature heparanase of l02_hpse_lysosome that every HS chain in the cell is
degraded by. The one rate added here sets how much heparanase activity a
given amount of surface capture produces.

Conditional on cell state. Release is proportional to the assembled
complex, which exists only while external proHPSE and surface SDC1 are
both supplied. It is also in competition with syntenin recruitment, so it
matters most when syntenin is scarce, which is the state l09_prohpse's own
"one exchangeable syntenin per loaded SDC1" makes reachable.

Evidence
- Event reference PMID 24788042 (Cell Mol Life Sci 2014;71:4457-70, title
  and journal verified at NCBI): processing of heparanase is
  mediated by the syndecan-1 cytoplasmic domain and involves syntenin and
  alpha-actinin. Used, as in l09_prohpse, for the route and its parts. The
  paper establishes that SDC1 mediates processing; it reports no off-rate,
  so the direction of the effect is taken from it and the number is not.
- No kinetic constant for proHPSE release from HS was found, and the
  packet carries none. The rate below is therefore the replaceable value
  in this module and is set, not measured.

Measured, borrowed, assumed
- Measured: that the SDC1 complex is what leads to heparanase processing,
  so that material leaving it is material not processed (PMID 24788042).
- Borrowed: the 0.1/T escape scale this cell uses for a complex that comes
  apart without help, as in l05_a2cdk2's inhibitor dissociation.
- Assumed: that release returns both partners unchanged, with no HS chain
  cleaved in the process; that the complex comes apart in one step; and
  that 0.1/T against the 1/T delivery of l09_prohpse leaves most captured
  proHPSE on the processing route, which is the reading consistent with
  the cited result. A larger value is the interesting comparison.
- The event names HS(6)-SDC1, the 6-O-sulfated chain. l12_sdc1_mvb's
  surface SDC1 does not resolve the sulfation state of its chains, and
  l11_sulf2's 6-O-desulfation acts on its own substrate, so the sulfation
  requirement is not represented here and no second SDC1 pool is declared
  for it. Recorded rather than silently absorbed: this reaction treats all
  surface SDC1 as competent to release what it bound.
- Not attempted: the HPSE2 competition for HS (PMID 20576607, the event's
  other reference, which concerns inhibition and not this step), and
  cleavage of the chain during release.

Material. One receptor and one proenzyme are returned to the pools they
came from, with nothing created or destroyed and no energy spent. No stock
is declared here: the complex, the external proenzyme and their policies
belong to l09_prohpse, and the surface receptor to l12_sdc1_mvb.

Comparison, once execution returns: with external proHPSE and surface SDC1
supplied, follow the complex, the syntenin-adapted form, lysosomal cargo,
mature heparanase and free surface SDC1, first at 0.1/T release and then
at 1/T, and check that mature heparanase falls as free receptor rises
while the proenzyme count is conserved across all its states.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_prohpse import bound, precursor
from runs.contributions.l12_sdc1_mvb import surface


class ProhpseRelease(Component):
    source = (
        "Reactome R-HSA-9941078 with its reference PMID 24788042: the "
        "SDC1-proHPSE complex comes apart and returns both partners. "
        "l09_prohpse captures proHPSE irreversibly, which fixes the "
        "processed fraction at one; this is the competing step. Borrow the "
        "0.1/T escape scale of l05_a2cdk2 for a complex that dissociates "
        "without help. No off-rate is reported for this pair, so the value "
        "is set and replaceable; it is what decides how much mature "
        "heparanase a given amount of surface capture yields."
    )
    complex_pool: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    proenzyme: Stock = reads_amount(U)
    escape = parameter(0.1 / T, nonnegative=True)
    release = cycle(
        rate=escape * complex_pool,
        per_cycle=[spend(1, complex_pool), form(1, receptor), form(1, proenzyme)],
        publish_extent=True,
    )


# No stock and no policy are declared here. The complex, the external
# proenzyme and their sharing policies belong to l09_prohpse; the surface
# receptor to l12_sdc1_mvb. This module only forms into those pools and
# spends the complex, which already carries a policy with its owner.
parts: tuple[Component, ...] = (
    ProhpseRelease(complex_pool=bound, receptor=surface,
                   proenzyme=precursor).named("l10b_prohpse_sdc1_release"),
)
start: dict[Stock, Quantity] = {}
