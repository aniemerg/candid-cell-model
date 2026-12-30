"""MOCS3 allocation between URM1 and MOCS2A.

O95396 GO:0042292 and GO:0061604. Human MOCS3 binding and adenylation
data (PMC3366815) motivate one enzyme pool. Assume alternative occupancy
with equal affinity, 1 U half-saturation for either carrier alone. Pool
persulfide transfer with adenylation and stop at charged MOCS2A.
Q7Z7A3 (UniProt CTU1 Function) supports CTU1-CTU2 participation.
Direct handoff and a further ATP to AMP per tRNA are assumptions.
Start with mcm5U plus any incoming ALKBH8 product and supply
sulfur explicitly. Assume unit catalytic rates per T at unit substrate
amounts and saturation by carriers for the first reaction."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c


class SulfurAllocation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    ctu: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    urm: Stock = reads_amount(U)
    mocs: Stock = reads_amount(U)
    urm_s: Stock = reads_amount(U)
    mocs_s: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(sulfur, capacity=ceiling * sulfur, grant=proportional)
    _common = activity * active * sulfur * atp / (urm + mocs + 1 * U)
    activate_urm = cycle(
        rate=_common * urm,
        per_cycle=[spend(1, urm), spend(1, sulfur), spend(1, atp),
                   form(1, urm_s), form(1, amp), form(1, ppi)], publish_extent=True,
    )
    activate_mocs = cycle(
        rate=_common * mocs,
        per_cycle=[spend(1, mocs), spend(1, sulfur), spend(1, atp),
                   form(1, mocs_s), form(1, amp), form(1, ppi)], publish_extent=True,
    )
    modify = cycle(
        rate=transfer * ctu * urm_s * target * atp,
        per_cycle=[spend(1, target), spend(1, urm_s), spend(1, atp),
                   form(1, product), form(1, urm), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class ThiolaseAssembly(Component):
    source = (
        "Q2VPK5, R-HSA-6782264, PMID 19017811. Conserved Ctu1-Ctu2 "
        "interaction (PMC2291126, fission yeast) motivates one of each "
        "per active unit. Assume stable binding with 0.1 U/T assembly at "
        "unit pools to balance existing 0.1/T retirement of intact pairs. "
        "Lower CTU2 supply limits sulfur transfer and leaves more activated "
        "URM1 available for protein conjugation."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * first * second,
        per_cycle=[spend(1, first), spend(1, second), form(1, pair)], publish_extent=True,
    )
    ceiling = parameter(2 / T, nonnegative=True)
    first_access = share(first, capacity=ceiling * first, grant=proportional)
    second_access = share(second, capacity=ceiling * second, grant=proportional)


ctu1 = cell.stock(cytosol, "free_ctu1", U)
ctu2 = cell.stock(cytosol, "free_ctu2", U)
active = cell.stock(cytosol, "active_mocs3", U)
ctu = cell.stock(cytosol, "active_ctu1_ctu2", U)
sulfur = cell.stock(cytosol, "mocs3_donatable_sulfur", U)
urm = cell.stock(cytosol, "urm1", U)
mocs = cell.stock(cytosol, "mocs2a", U)
urm_s = cell.stock(cytosol, "urm1_thiocarboxylate", U)
mocs_s = cell.stock(cytosol, "mocs2a_thiocarboxylate", U)
target = cell.stock(cytosol, "mcm5u_trna", U)
product = cell.stock(cytosol, "mcm5s2u_trna", U)
reaction = SulfurAllocation(
    active=active,
    ctu=ctu,
    sulfur=sulfur,
    urm=urm,
    mocs=mocs,
    urm_s=urm_s,
    mocs_s=mocs_s,
    target=target,
    product=product,
    atp=atp_c,
    amp=amp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (
    reaction, ThiolaseAssembly(first=ctu1, second=ctu2, pair=ctu),
    synthesis(active, 0.1 * U / T, source="Balance unit active MOCS3."),
    *(synthesis(subunit, 0.2 * U / T, source="Balance free loss and CTU assembly at unit pools.")
      for subunit in (ctu1, ctu2)),
    *(degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime for free and assembled forms.")
      for enzyme in (active, ctu, ctu1, ctu2)),
)
start: dict[Stock, Quantity] = {
    active: 1 * U,
    ctu1: 1 * U,
    ctu2: 1 * U,
    ctu: 1 * U,
    sulfur: 0 * U,
    urm: 1 * U,
    mocs: 1 * U,
    urm_s: 0 * U,
    mocs_s: 0 * U,
    target: 1 * U,
    product: 0 * U,
}


# MOCS3 (UniProt O95396, RHEA:43616) supplies the cytosol pool read by SulfurAllocation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MOCS3", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
