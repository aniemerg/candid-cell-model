"""Trace a newly loaded aconitase cohort in the matrix.

Supply apo ACO2 and oxidized FDX2 and compare lower FDXR activity.
One NADPH supplies two one-electron transfers per completed fusion.
Two early clusters stay on each loaded recipient as one [4Fe-4S].
New activity couples citrate synthase to IDH3. This resolves late
fusion for ACO2 only. l01_niaufx retains buffered early reduction.

R-HSA-2395502 resolves the reduced flavin. NADPH charges bound FAD by
one hydride (R-HSA-2395517) and FDXR:FADH2 then reduces two ferredoxins
(R-HSA-2395516). FDX2 fusion, the FDX1 clients of l03_star and l03_lias
and the reverse route of l03_fdxr_return all meet at this one charged pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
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
        "as one pair. Recombinant human FDXR carries one FAD and is reduced "
        "by NADPH before it reduces ferredoxin (PMID 1567230). Borrow the "
        "bovine adrenodoxin reductase FAD midpoint near -291 mV (Lambeth "
        "and Kamin 1976, J Biol Chem 251:4299, not rechecked for the human "
        "enzyme) against NADP+/NADPH -320 mV at pH 7 and 310 K, giving "
        "exp(2*29/26.7) about 8.8 toward FADH2. Assume hydride transfer "
        "outruns ferredoxin reduction, as in the bovine enzyme: 4/(U T) "
        "charging and 0.667/(U T) transfer keep the earlier 1/T NADPH "
        "turnover at 1 U FDXR, 1 U NADPH and 2 U oxidized carrier. Both "
        "rates are assumed, not measured. Mass action in NADPH omits "
        "site saturation, and the 8/T grant ceiling stands in for it. "
        "Borrow l01_niaufx late rate at 2 U reduced carrier. Linear "
        "carrier dependence approximates sequential reuse and lumps the "
        "semiquinone. Hold FDX2 and recipient cohorts closed over a short "
        "assay."
    )
    enzyme: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    hydride = parameter(4 / (U * T), nonnegative=True)
    release = parameter(0.455 / (U * T), nonnegative=True)
    transfer = parameter(0.667 / (U * T), nonnegative=True)
    loading = parameter(0.125 / (U * U * U * U * T), nonnegative=True)
    ceiling = parameter(8 / T, nonnegative=True)
    # One policy per flavin state. Charging, return and turnover draw the FAD
    # form. Ferredoxin reduction, hydride release and turnover draw FADH2.
    fad_form = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    fadh2_form = share(charged, capacity=ceiling * charged, grant=proportional)
    charge = cycle(
        rate=hydride * enzyme * donor,
        per_cycle=[move(1, enzyme, charged), move(1, donor, spent)],
        publish_extent=True,
    )
    discharge = cycle(
        rate=release * charged * spent,
        per_cycle=[move(1, charged, enzyme), move(1, spent, donor)],
        publish_extent=True,
    )
    # One extent still counts one NADPH equivalent as two reduced carriers.
    reduce = cycle(
        rate=transfer * charged * oxidized,
        per_cycle=[move(1, charged, enzyme), move(2, oxidized, reduced)],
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


# active_fdxr is the FAD form able to accept a hydride or two returned electrons.
fdxr = cell.stock(matrix, "active_fdxr", U)
charged = cell.stock(matrix, "fdxr_fadh2", U)
oxidized = cell.stock(matrix, "fdx2_oxidized", U)
reduced = cell.stock(matrix, "fdx2_reduced", U)
apo = cell.stock(matrix, "apo_aco2", U)
holo = cell.stock(matrix, "active_aco2", U)
chain = FerredoxinReduction(
    enzyme=fdxr, charged=charged, donor=l03_p5cs.nadph, spent=l03_p5cs.nadp, oxidized=oxidized,
    reduced=reduced, machinery=isc.machinery, small=isc.small, apo=apo, holo=holo,
)
aconitase = MatrixAconitase(active=holo, citrate=l03_pdk4.citrate, isocitrate=l10_idh3.isocitrate)
supply = synthesis(fdxr, 0.05 * U / T, source="Assume steady active FDXR delivery at 1 U.")
loss = degradation(fdxr, 0.05 / T, source="Borrow illustrative late ISC turnover.")
charged_loss = degradation(
    charged, 0.05 / T,
    source=(
        "Same protein and lifetime as the FAD form. A retired charged chain "
        "takes its hydride with it. On this model's shared U scale that "
        "debits up to 0.05 U NADPH per T at 1 U FDXR, far more than the "
        "real enzyme to NADPH ratio would. Unknown FDXR half-life; no row "
        "in the hepatocyte table."
    ),
)
parts: tuple[Component, ...] = (chain, aconitase, supply, loss, charged_loss)
# No extra FDX2 or ACO2 pulse in the reference scenario.
# Start near the charging balance at NADPH at or above NADP+ (FADH2 share
# at least 0.9), so the first T neither drains nor floods matrix NADPH.
start: dict[Stock, Quantity] = {
    fdxr: 0.1 * U, charged: 0.9 * U, oxidized: 0 * U, reduced: 0 * U, apo: 0 * U, holo: 0 * U,
}
