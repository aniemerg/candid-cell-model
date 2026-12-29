"""Trace a newly loaded aconitase cohort in the matrix.

Supply apo ACO2 and oxidized FDX2 and compare lower FDXR activity.
One NADPH supplies two one-electron transfers per completed fusion.
Two early clusters stay on each loaded recipient as one [4Fe-4S].
New activity couples citrate synthase to IDH3. This resolves late
fusion for ACO2 only. l01_niaufx retains buffered early reduction.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l01_niaufx as isc, l03_p5cs, l03_pdk4, l10_idh3
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FerredoxinReduction(Component):
    source = (
        "P22570 row 206800 (IDA) and PMC7456137, reconstituted human "
        "aconitase maturation requires FDXR, FDX2 and NADPH for reductive "
        "cluster fusion on ISCA machinery. Count two sequential transfers "
        "as one pair. Assume 1/T NADPH turnover at 1 U FDXR and 2 U "
        "oxidized carrier. Borrow l01_niaufx late rate at 2 U reduced "
        "carrier. Linear carrier dependence approximates sequential reuse. "
        "Hold FDX2 and recipient cohorts closed over a short assay."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    loading = parameter(0.125 / (U * U * U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * donor * oxidized,
        per_cycle=[spend(1, donor), spend(2, oxidized), form(1, spent), form(2, reduced)],
        publish_extent=True,
    )
    fuse = cycle(
        rate=loading * machinery * small * small * reduced * apo,
        per_cycle=[spend(2, small), spend(2, reduced), spend(1, apo),
                   form(2, oxidized), form(1, holo)],
        publish_extent=True,
    )


class MatrixAconitase(Component):
    source = (
        "IUBMB EC 4.2.1.3. Collapse cis-aconitate and borrow the "
        "6:91 equilibrium isocitrate:citrate ratio. Assume dilute pools, "
        "1/T reverse turnover at unit loaded ACO2 and proportional "
        "sharing with IDH3 above 3/T."
    )
    active: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    isocitrate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(isocitrate, capacity=ceiling * isocitrate, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    forward = flow(source=citrate, target=isocitrate, rate=(6 / 91) * activity * active * citrate)
    reverse = flow(source=isocitrate, target=citrate, rate=activity * active * isocitrate)


fdxr = cell.stock(matrix, "active_fdxr", U)
oxidized = cell.stock(matrix, "fdx2_oxidized", U)
reduced = cell.stock(matrix, "fdx2_reduced", U)
apo = cell.stock(matrix, "apo_aco2", U)
holo = cell.stock(matrix, "active_aco2", U)
chain = FerredoxinReduction(
    enzyme=fdxr, donor=l03_p5cs.nadph, spent=l03_p5cs.nadp, oxidized=oxidized,
    reduced=reduced, machinery=isc.machinery, small=isc.small, apo=apo, holo=holo,
)
aconitase = MatrixAconitase(active=holo, citrate=l03_pdk4.citrate, isocitrate=l10_idh3.isocitrate)
supply = synthesis(fdxr, 0.05 * U / T, source="Assume steady active FDXR delivery at 1 U.")
loss = degradation(fdxr, 0.05 / T, source="Borrow illustrative late ISC turnover.")
parts: tuple[Component, ...] = (chain, aconitase, supply, loss)
# No extra FDX2 or ACO2 pulse in the reference scenario.
start: dict[Stock, Quantity] = {fdxr: 1 * U, oxidized: 0 * U, reduced: 0 * U, apo: 0 * U, holo: 0 * U}
