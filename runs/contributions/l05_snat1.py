"""A finite glutamine pulse couples the sodium pump to tRNA charging.

Q9H2H9 GO:0005295 and GO:0015186. Rat SNAT1 in Xenopus oocytes
(PMID 12684517) gave glutamine K0.5 about 0.3 mM. Borrow the saturation
shape and midpoint with a local bath calibration of 1 U glutamine per mM.
Follow l10_nak's adjacent bath convention. Assume one Na per glutamine,
inward drive over the pulse, no leak, voltage change or competing solute.
Use the initial 3 U external sodium as reference. No Na concentration
calibration. Human QARS1 UniProt P47897 reaction supplies stoichiometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions import l10_nak as pump
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c


class GlutaminePulse(Component):
    source = (
        "PMID 12684517 and P47897. At 1 U carrier and reference Na assume "
        "0.3 U/T maximum uptake, comparable to Na pump flux. At 1 U ATP, "
        "ligase and tRNA assume a 1 T glutamine charging timescale."
    )
    surface: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sodium_out: Stock = reads_amount(U)
    sodium_in: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    transport = parameter(0.1 / (U * T), nonnegative=True)
    charge = parameter(1 / (U * U * U * T), nonnegative=True)
    uptake = cycle(
        rate=transport * surface * sodium_out * outside / (outside + 0.3 * U),
        per_cycle=[spend(1, outside), spend(1, sodium_out), form(1, inside), form(1, sodium_in)],
        publish_extent=True,
    )
    ligate = cycle(
        rate=charge * enzyme * trna * inside * atp,
        per_cycle=[spend(1, trna), spend(1, inside), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


snat1 = cell.stock(cytosol, "surface_snat1", U)
qars1 = cell.stock(cytosol, "active_qars1", U)
outside = cell.stock(cytosol, "glutamine_outside", U)
glutamine = cell.stock(cytosol, "glutamine", U)
trna = cell.stock(cytosol, "trna_gln", U)
charged = cell.stock(cytosol, "gln_trna_gln", U)
pulse = GlutaminePulse(
    surface=snat1, enzyme=qars1, outside=outside, inside=glutamine,
    sodium_out=pump.sodium_out, sodium_in=pump.sodium_in,
    atp=atp_c, amp=amp, ppi=ppi, trna=trna, charged=charged,
)
parts: tuple[Component, ...] = (
    # QARS1 charging here, ASCT2 exchange, KYAT1, the purinosome and the
    # matrix entry of l03_glutamine_entry all draw on cytosolic glutamine,
    # which had no published split. One policy, with its owner.
    Access(pool=glutamine).named("cytosolic_glutamine_access"),
    pulse,
    *(
    process for protein in (snat1, qars1) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume arrival balanced at 1 U active protein."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime, slow versus charging."),
    )
))
# Add the bath pulse explicitly. No previously charged molecules in this cohort.
start: dict[Stock, Quantity] = {
    snat1: 1 * U, qars1: 1 * U, outside: 0 * U, glutamine: 0 * U, trna: 1 * U, charged: 0 * U,
}
