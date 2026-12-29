"""UPM-P56817. A bisecting GlcNAc keeps BACE1 out of the lysosome.

PMID 25592972 (Kizuka et al. 2015, mouse brain and cultured cells,
read at PMC4328647): MGAT3 puts a bisecting GlcNAc on BACE1. Without
MGAT3, BACE1 shifts from early endosomes, where APP is, to late
endosomes and lysosomes, is degraded faster and cleaves less APP. The
UniProt P56817 PTM note marks this for the human enzyme as inferred
by similarity.

l09_bace1 holds one mature BACE1 pool that basal loss, BIN1 (l06_bin1)
and SNX6 (l01b_bace1_snx6) all remove. Here MGAT3 spends Golgi
UDP-GlcNAc to turn part of it into a bisected form. That form cleaves
the same APP and is not offered to either lysosomal sorter. At equal
APP and BIN1 vary MGAT3 and compare total BACE1, sAPPbeta and C99
held by gamma-secretase. The same MGAT3 and donor serve the glycans of
l02_mgat3 and l02_mgat1. Count BACE1 as plain, bisected, sorted or
lysosomal. MGAT3 starts at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_mgat3 import active as mgat3
from runs.contributions.l03_dystroglycan import udp
from runs.contributions.l09_bace1 import active, app, shed, stub
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_slc35a5 import lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BaceBisection(CoreM3Step):
    source = (
        "PMID 25592972, no transfer rate. Borrow the dilute 1/(U U T) "
        "MGAT3 step of l02_mgat3. Assume endomembrane BACE1 revisits "
        "the Golgi and that one bisected glycan per molecule is enough."
    )


class BisectedShedding(Component):
    source = (
        "PMID 25592972 finds the change in APP cleavage follows location. "
        "Assume bisected BACE1 keeps the turnover and half response of "
        "l09_bace1, whose values are illustrative. The C99 stub joins "
        "the shared secretase route there."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    half = parameter(0.25 * U, nonnegative=True)
    activity = parameter(0.5 / T, nonnegative=True)
    cut = cycle(rate=activity * enzyme * substrate / (half + substrate),
                per_cycle=[move(1, substrate, stub), form(1, ectodomain)], publish_extent=True)


# Plain BACE1 keeps its policy in l06_bin1, APP in l09_itm2c, the donor in l10_st3gal1.
bisected = cell.stock(cytosol, "endomembrane_bisected_bace1", U)
parts: tuple[Component, ...] = (
    BaceBisection(active=mgat3, site=active, donor=lumen, product=bisected,
                  released=udp).named("l09_mgat3_bace1_bisection"),
    BisectedShedding(enzyme=bisected, substrate=app, ectodomain=shed,
                     stub=stub).named("l09_bisected_bace1_app"),
    degradation(bisected, 0.05 / T, source=(
        "PMID 25592972, slower loss with the glycan, no half-life read. Assume "
        "half the 0.1/T of plain BACE1.")),
)
start: dict[Stock, Quantity] = {bisected: 0 * U}
