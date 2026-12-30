"""CPX-6862 human mitochondrial BOLA1-GLRX5 [2Fe-2S] complex.

Complex Portal CPX-6862 (ECO:0000353, human table line 941): one
BOLA1 Q9Y3E2, one GLRX5 Q86SX6, one glutathione and one [2Fe-2S].
PMID 28483642 (Nasta 2017, purified human proteins, NMR and
spectroscopy): the BOLA1 complex forms in preference to the BOLA3
complex through tighter cluster binding, and holds a reduced
Rieske-type cluster where BOLA3-GLRX5 holds an oxidized one.
PMID 22746225 (human cells) reports the BOLA1-GLRX5 interaction.
PMID 27532772 (yeast Bol1 and Bol3, human proteins complement)
finds overlapping roles in late [4Fe-4S] delivery to lipoate
synthase and succinate dehydrogenase. No human BOLA1 client is
established, so none is assigned here.

Limiting component and competing assemblies. Unpaired GLRX5 in
l03_glrx5 already splits between BOLA3 (l01_bola3 delivery to the
small ribosomal subunit) and the GLRX5 pair that loads NDUFS7 N2
in l03_ndufs8. BOLA1 is a third draw on that chain pool. What the
finished complex does here: it takes one transferable [2Fe-2S] from
the l01_niaufx pool and returns it slowly, so it withholds clusters
from METTL17, N2 and BOLA3 loading when clusters are scarce and
gives them back later. A holder, with trafficking left open.

Glutathione buffered as in l01_bola3. Cluster redox state and the
electron for the reduced form are not tracked. Niu PMID 35579278
EV2 Tab3 row 6871 gives 2.44e5 GLRX5 copies per hepatocyte and no
BOLA1 estimate in the packet. BOLA1 scale unknown, not zero.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_niaufx import small
from runs.contributions.l03_glrx5 import loss, single
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Bola1Holder(Component):
    source = (
        "Assumed. Match the l03_glrx5 one chain/T commitment at unit "
        "free inputs and the l01_bola3 unit cluster loading scale, with "
        "no measured preference in apo pairing. PMID 28483642 gives "
        "the rank only: tighter cluster binding than BOLA3-GLRX5. "
        "Encode it as a tenfold slower return than the 0.25/T used "
        "for BOLA3. Keep the heterodimer paired over the pulse."
    )
    single: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.025 / T, nonnegative=True)
    recruit = cycle(rate=assembly * single * partner,
                    per_cycle=[spend(1, single), spend(1, partner), form(1, apo)],
                    publish_extent=True)
    bind = cycle(rate=loading * cluster * apo,
                 per_cycle=[spend(1, cluster), move(1, apo, holo)], publish_extent=True)
    unload = cycle(rate=exchange * holo,
                   per_cycle=[move(1, holo, apo), form(1, cluster)])


bola1 = cell.stock(matrix, "unpaired_bola1", U)
apo = cell.stock(matrix, "bola1_glrx5_apo", U)
holo = cell.stock(matrix, "cpx6862_loaded", U)
parts: tuple[Component, ...] = (
    Bola1Holder(single=single, partner=bola1, apo=apo, holo=holo,
                cluster=small).named("l03b_bola1_glrx5_holder"),
    # Assumed. A quarter unit of unpaired BOLA1 at rest, equal to the
    # BOLA3-GLRX5 capacity in l01_bola3, for an equal-partner comparison.
    # Absorbs transcription, translation, import and processing. No
    # Translation makes BOLA1. Loss borrows the GLRX5 hepatocyte
    # half-life at 10 min/T from l03_glrx5, for want of a BOLA1 value.
    synthesis(bola1, loss * (0.25 * U), source="Balance assumed quarter-unit unpaired BOLA1."),
    degradation(bola1, loss, source="Borrow GLRX5 half-life proxy, PMID 29449567 row 1803."),
    Access(pool=bola1).named("l03b_bola1_free_access"),
)
# Illustrative. At matched GLRX5 supply vary BOLA1 and compare N2
# loading, mtSSU cluster delivery and METTL17 loading. Each
# heterodimer holds one GLRX5 and one BOLA1. Clusters taken equal
# bind minus unload extents and stay counted in holo.
start: dict[Stock, Quantity] = {bola1: 0.25 * U, apo: 0 * U, holo: 0 * U}

parts = (*parts, *shared_draws(apo, holo))
