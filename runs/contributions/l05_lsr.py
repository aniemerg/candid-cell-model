"""Q86X29 LSR. A fatty-acid-gated receptor that takes native LDL
from the pool shared with LDLR.

Reactome R-HSA-8933258 (LDL clearance): the LSR trimer binds LDL.
Yen et al., J Biol Chem 1999 (liver receptor cloning) and the
earlier binding work of the same group show that lipoprotein binding
to this receptor needs free fatty acid, which is why it is called
lipolysis stimulated. The human event is inferred in Reactome, so
the gate is transferred as a hypothesis. No LSR stock existed. It is
declared here in trimer units, and the tight junction pool of
GO:0070160 is a different cohort that is not modeled.

Limiting subunit: fatty-acid-competent surface trimers. With no
outside fatty acid the receptor stays closed, so the route is
conditional on the exchangeable palmitate of l08_fabp1, read as the
permissive lipid and not consumed. Changed amounts: each bound
particle leaves the outside native LDL of l02_galnt11 that LDLR
glycoforms, LRP6 and biglycan also draw on, and each uptake adds one
particle to the endosomal LDL that existing lysosomal routes use,
without spending an LDLR. At fixed LDL vary outside fatty acid and
compare LDLR-bound particles and delivered LDL. Trimers are conserved
over resting + competent + loaded + returning + loss.

Assumed: 1/(U T) opening, binding and 2 T residences, 0.5/T uptake
and return as for MSR1, a 0.4 U standing receptor with 20 T
lifetime. No measured affinity. One particle per trimer. VLDL and
remnant binding (R-HSA-8933292) are left to their own event.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_galnt11 import delivered, ldl
from runs.contributions.l08_fabp1 import bath
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GatedLipoproteinUptake(Component):
    source = (
        "R-HSA-8933258; Yen et al. 1999 for the fatty acid requirement. "
        "Rates are assumed unit scales borrowed from l11_msr1 and "
        "l06_lrp6_ldl. Fatty acid is read, not consumed."
    )
    lipid: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    opening = parameter(1 / (U * T), nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    activate = cycle(rate=opening * lipid * resting, per_cycle=[move(1, resting, competent)])
    relax = cycle(rate=closing * competent, per_cycle=[move(1, competent, resting)])
    bind = cycle(rate=binding * competent * particle,
                 per_cycle=[move(1, competent, loaded), spend(1, particle)])
    leave = cycle(rate=escape * loaded,
                  per_cycle=[move(1, loaded, competent), form(1, particle)])
    enter = cycle(rate=uptake * loaded,
                  per_cycle=[move(1, loaded, returning), form(1, delivered)],
                  publish_extent=True)
    recycle = flow(source=returning, target=resting, rate=recycling * returning)


resting, competent, loaded, returning = stocks = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_lsr_trimer", "fatty_acid_competent_lsr_trimer",
        "lsr_trimer_native_ldl", "recycling_lsr_trimer",
    )
)
parts: tuple[Component, ...] = (
    GatedLipoproteinUptake(lipid=bath, resting=resting, competent=competent, particle=ldl,
                           loaded=loaded, returning=returning,
                           delivered=delivered).named("l05_lsr_gated_ldl_uptake"),
    *(Access(pool=x).named("l05_lsr_access_" + label) for x, label in (
        (resting, "resting"), (competent, "competent"), (loaded, "loaded"),
    )),
    synthesis(resting, 0.02 * U / T, source="Assumed standing supply of assembled trimers. No Translation exists."),
    degradation(resting, 0.05 / T, source="Assume 20 T resting surface lifetime."),
)
# Resting trimers at their supply balance, 0.02 U/T over 0.05/T.
start: dict[Stock, Quantity] = {resting: 0.4 * U, competent: 0 * U, loaded: 0 * U, returning: 0 * U}
