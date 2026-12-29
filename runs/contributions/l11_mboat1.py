"""ER lysoPS reacylation draws oleoyl-CoA away from GPAT3 and LPEAT2.

Compare phosphatidic acid precursors and plasmalogen completion under
a lysoPS pulse. Count one serine head per lysoPS or PS and one CoA
released per sn-2 ester formed. No serine base exchange here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_ptdss2 import ps
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PSRemodeling(Component):
    source = (
        "Q6ZNC8 RHEA:33191 PMID 18772128 human MBOAT1 substrate panel "
        "supports 1-acyl lysoPS and oleoyl-CoA. Restrict acceptors to "
        "lysoPS in this pulse. Assume rapid ER mixing with PTDSS2 diacyl "
        "PS, dropping chain identity. Borrow LPEAT2 unit-input transfer "
        "rate and its allocation of SCD5 product."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, released), move(1, acceptor, product)], publish_extent=True)


active = cell.stock(cytosol, "er_active_mboat1", U)
lyso = cell.stock(cytosol, "er_1_acyl_lyso_ps", U)
parts: tuple[Component, ...] = (
    PSRemodeling(enzyme=active, donor=oleoyl, acceptor=lyso, product=ps, released=coa),
    synthesis(active, 0.02 * U / T, source="Assume balanced delivery at 1 U as for LPEAT2."),
    degradation(active, 0.02 / T, source="Borrow LPEAT2 50 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lyso: 0 * U}
