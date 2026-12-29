"""Reallocate SMRT-HDAC3 to the RARalpha/RXRalpha promoter pool.

Q9Y618 GO:0042974 and UniProt Q9Y618 Subunit support association with
unliganded RARalpha. Here RARB2 is the target gene. Reuse l04_rxra's
permissive fraction as a proxy for ligand and coactivator availability.
Its complement permits SMRT capture. This assumes SRC-1 availability
tracks ligand. Receptor remains promoter-bound until cofactor release.

Compare equal receptor and SMRT pulses at partial permissiveness with
capture enabled or disabled. Include occupied in receptor and active
HDAC3 balances. Assume bound enzyme escapes PP4 during residence but
retains K27 activity. Dephosphorylated complexes are outside this route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_rxra as rar, l07_pp4 as pp
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked

response, = (p for p in rar.parts if isinstance(p, rar.RetinoidResponse))


class CorepressorCapture(Component):
    source = "Q9Y618. Match p300 exchange scales on complementary receptor states."
    receptor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(
        rate=association * (1 - response.permissive) * receptor * free,
        per_cycle=[spend(1, receptor), spend(1, free), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, receptor), form(1, free)],
    )
    erase = flow(
        source=substrate, target=product, rate=pp.pulse.activity * occupied * substrate,
        publish_total=True,
    )


occupied = cell.stock(nucleus, "rarb2_smrthdac3", U)
start: dict[Stock, Quantity] = {occupied: 0 * U}
capture = CorepressorCapture(
    receptor=rar.bound, free=pp.hdac3_p, occupied=occupied, substrate=acetylated, product=unmarked,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=pp.hdac3_p).named("smrt_hdac3_access"), capture,
)
