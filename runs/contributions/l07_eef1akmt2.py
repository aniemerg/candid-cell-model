"""Cytosolic K318 methylation before the first EEF1A1 GDP loading.

Q5JPI9 isoform 2 RHEA:54192, PMID 25144183 and PMID 38199565.
Track only an additional newly available EEF1A1 cohort. Assume a
finite encounter window ending on GDP binding. All forms enter the
same eEF1B exchange cycle, with no inferred translation-rate effect
of the mark. No second pass over recycled EEF1A1 or lysosomal clients.

Move 0.5 U accessible EEF1A1 from l09_abtb1.client to bare and compare
0 and 1 U enzyme at matched GDP. Track K318me3 delivery to eEF1B and
SAM remaining for tRNA modification. Include loaded GDP with bound
nucleotide and count methyl equivalents on free plus delivered chains.
Each methyl costs one SAM and releases one SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_mettl22 import KinMethylation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_cyclase import gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class K318Transfer(KinMethylation):
    source = (
        "PMID 25144183. Use METTL22 distributive 0.5/T capacity and "
        "1 U half-scales. Rapid nucleocytosolic SAM/SAH exchange, protons buffered."
    )


class FirstGdp(Component):
    source = "R-HSA-156910. Borrow eEF1B GDP capture for each mark state."
    apo: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * apo * gdp, per_cycle=[move(1, apo, bound), spend(1, gdp)],
                 publish_extent=True)


active = cell.stock(cytosol, "active_eef1akmt2_iso2", U)
states = tuple(cell.stock(cytosol, f"eef1a1_k318_me{i}", U) for i in range(4))
bare, mono, di, tri = states
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
parts: tuple[Component, ...] = (
    K318Transfer(enzyme=active, zero=bare, mono=mono, di=di, tri=tri, donor=sam, spent=sah),
    *(FirstGdp(apo=s, gdp=gdp, bound=inactive).named(f"k318_gdp_{i}") for i, s in enumerate(states)),
    *(RemodelerAccess(pool=s).named(f"k318_access_{i}") for i, s in enumerate(states[:3])),
    pt.synthesis(active, 0 * U / T, source="Optional active isoform 2 pulse."),
    pt.degradation(active, 0.05 / T, source="Borrow CAMKMT cytosolic 20 T lifetime."),
)
