"""A membrane 3-M assembly redistributes CUL7–FBXW8 from IRS1.

O75147. PMC6763242 supports phosphorylation-dependent CCDC8–OBSL1
assembly, recruitment of CUL7 and LL5beta association and turnover.
Supply CCDC8 already marked on Ser142 and Ser146. Test the available
unmodified FBXW8 fraction only. Compare IRS1 commitment and shared
proteasome demand as OBSL1 varies. Pair, active and occupied retain
both CCDC8 phosphates and OBSL1. The last two also retain one ligase.
Count one LL5beta in occupied, tagged, busy and products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_fbxw8 import Recognition, donor, ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembraneAssembly(Component):
    source = (
        "Assume one partner per available assembly unit and ordered "
        "reversal. Borrow 1 T unit recognition and 2 T dwell from "
        "the IRS1 comparison. Assembled ligase protected until release."
    )
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * site * partner,
                    per_cycle=[move(1, site, assembled), spend(1, partner)])
    release = cycle(rate=off * assembled,
                    per_cycle=[move(1, assembled, site), form(1, partner)])


class Ll5Recognition(Recognition):
    source = (
        "Model accessible membrane LL5beta with the same reversible "
        "capture and single precharged ubiquitin package as IRS1. "
        "Lump membrane departure with commitment. No chain length assigned."
    )


site, adapter, pair, active, client, occupied, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "ccdc8_ps142_ps146", "membrane_available_obsl1", "ccdc8_obsl1", "ccdc8_obsl1_cul7_fbxw8",
        "membrane_phldb2", "three_m_bound_phldb2", "tagged_phldb2", "proteasome_phldb2", "phldb2_peptides",
    )
)
parts: tuple[Component, ...] = (
    MembraneAssembly(site=site, partner=adapter, assembled=pair).named("ccdc8_obsl1_pair"),
    MembraneAssembly(site=pair, partner=ligase, assembled=active).named("membrane_cul7"),
    *(Access(pool=s).named("obsl1_access_" + s.key.replace(".", "_")) for s in (pair, active, occupied)),
    Ll5Recognition(free=active, client=client, complexed=occupied, donor=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_phldb2"),
    Process(bound=busy, free=free, products=products).named("process_phldb2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
