"""PANK4 removes a phosphate before adenylation, without spending ATP.

Q9NVE7 GO:0016791 EXP 716138, NOT GO:0004594 IMP 716136. Human cell
and biochemical evidence doi:10.1038/s41586-022-04984-8 supports
4'-phosphopantetheine hydrolysis. This is downstream of, and chemically
distinct from, the phosphopantothenate in l06_pank2. Supply the later
intermediate explicitly. Human COASY (PMID 11923312, UniProt Q6GS23)
provides both forward activities. Assume a cytosol-accessible fraction
and free intermediate exchange with the candidate l12_dcakd route.
The first ATP contributes its adenylate to CoA and releases PPi.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_naa80 import coa
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dcakd import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoaBranch(Component):
    source = (
        "Assume independent COASY domains, matched 1 T processing at unit "
        "inputs and two pools/T access. Forward window, buffered water."
    )
    phosphatase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    kinase = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    downstream = share(intermediate, capacity=limit * intermediate, grant=proportional)
    divert = cycle(
        rate=hydrolysis * phosphatase * donor,
        per_cycle=[spend(1, donor), form(1, diverted), form(1, pi)],
        publish_extent=True,
    )
    adenylate = cycle(
        rate=transfer * synthase * donor * atp,
        per_cycle=[spend(1, donor), spend(1, atp), form(1, intermediate), form(1, ppi)],
        publish_extent=True,
    )
    phosphorylate = cycle(
        rate=kinase * synthase * intermediate * atp,
        per_cycle=[spend(1, intermediate), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


pank4 = cell.stock(cytosol, "active_pank4", U)
coasy = cell.stock(cytosol, "active_coasy", U)
substrate = cell.stock(cytosol, "phosphopantetheine", U)
pantetheine = cell.stock(cytosol, "pantetheine", U)
path = CoaBranch(phosphatase=pank4, synthase=coasy, donor=substrate, diverted=pantetheine,
                 intermediate=precursor, product=coa, atp=atp_c, adp=adp_c, ppi=ppi, pi=phosphate_c)
parts: tuple[Component, ...] = (
    path,
    *(part for enzyme in (pank4, coasy) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume matched initial replacement."),
        degradation(enzyme, 0.1 / T, source="Match DCAKD 10 T lifetime."),
    )),
)
# Optional substrate pulse. Count pantetheine plus adenylation extent against intake.
start: dict[Stock, Quantity] = {pank4: 1 * U, coasy: 1 * U, substrate: 0 * U, pantetheine: 0 * U}
