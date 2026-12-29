"""Starved cells let PEX2 tag PMP70, and NBR1 carries the peroxisome away.

P28328, PMID 27597759 (Sargent et al. 2016, J Cell Biol, mammalian cells and
an animal model): PEX2 is the E3 ligase for mammalian pexophagy, its
expression leads to gross ubiquitination of peroxisomes and their NBR1-
dependent autophagic degradation, PEX5 and PMP70 (ABCD3) are its substrates
during amino acid starvation, and PEX2 itself is upregulated by starvation and
rapamycin, which points at mTORC1. The GO rows give protein monoubiquitination
and ubiquitin protein ligase activity, part of pexophagy, from that study.

The cell tags PEX5 for pexophagy through ATM in l09_pex5_k209 and carries that
patch away with p62 in l09_pexophagy and NBR1 in l09_nbr1. The other substrate
was missing. Here free PEX2 of l09_pex12 and its disulfide form from
l09_pex2_redox each move one ubiquitin package of l09_fem1a onto the ABCD3
dimer of l06_thca_entry, and the tagged dimer takes the direct NBR1 route of
l09_nbr1 through phagophore closure and lysosomal delivery.

So a tagged dimer leaves the transporter pool that carries THCA-CoA into the
peroxisome for bile acid oxidation, and it competes with the PEX5 patches for
free NBR1, phagophore lipid and fusion-ready lysosomes. Tagging is scaled by
low mTORC1 of l06_gator, which stands for amino acid starvation. mTORC1 starts
at 0.5 U and free PEX2 at 0.1 U, so a slow basal tagging runs by default.

Compare peroxisomal THCA-CoA and PEX5 patch delivery across mTORC1 and PEX2
inputs. The ubiquitin travels with the cargo and is not recovered, as on the
other autophagic routes. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l06_gator import active as mtorc1
from runs.contributions.l06_thca_entry import abcd3
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_nbr1 import DirectRecruitment, nbr1
from runs.contributions.l09_pex12 import pex2
from runs.contributions.l09_pex2_redox import bridged
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class StarvationTagging(Component):
    source = (
        "PMID 27597759 for the ligase, the substrate, the starvation "
        "condition and the NBR1 route. No rate is reported. Borrow the "
        "1/(U² T) transfer of l09_spop with one precharged package for the "
        "single ubiquitin, and assume a half response at 0.5 U mTORC1, its "
        "starting amount, so activity doubles as signalling falls. The paper "
        "ascribes the effect to raised PEX2 expression; the supply in "
        "l09_pex2_redox is fixed, so this gate stands in for it. Both PEX2 "
        "forms are assumed equally active, as in l09_pex2_redox. Gross "
        "ubiquitination of the whole membrane is reduced to one tag per "
        "dimer, and which lysine is used is not resolved."
    )
    ligase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    tag = cycle(
        rate=transfer * ligase * transporter * donor * half / (half + signal),
        per_cycle=[move(1, transporter, tagged), spend(1, donor)],
        publish_extent=True,
    )


tagged = cell.stock(peroxisome, "abcd3_dimer_ub", U)
patch, carrier, arrived = (
    cell.stock(peroxisome, "pmp70_nbr1_" + state, U)
    for state in ("patch", "pexophagy_carrier", "pexophagy_delivered")
)
# ABCD3, PEX2 in both forms, NBR1, the packages and the autophagy machinery
# keep their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    StarvationTagging(ligase=pex2, signal=mtorc1, transporter=abcd3, donor=donor,
                      tagged=tagged).named("l09_pex2_tags_pmp70"),
    StarvationTagging(ligase=bridged, signal=mtorc1, transporter=abcd3, donor=donor,
                      tagged=tagged).named("l09_pex2_disulfide_tags_pmp70"),
    Access(pool=tagged).named("l09_abcd3_dimer_ub_access"),
    DirectRecruitment(patch=tagged, receptor=nbr1, cluster=patch).named("l09_nbr1_pmp70_patch"),
    ph.Expansion(catalyst=ph.active, cargo=patch, charged=ph.charged,
                 lipid=ph.lipid, closed=carrier).named("l09_pmp70_closure"),
    ph.AutophagicDelivery(closed=carrier, ready=ph.ready, cis=ph.cis, delivered=arrived,
                          outer=ph.outer, available=lys.ready,
                          spent=lys.spent).named("l09_pmp70_delivery"),
)
# Each tagged, clustered, closed and delivered unit counts one ABCD3 dimer
# with its one ubiquitin, and the clustered states one NBR1 as well.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, patch, carrier, arrived)}
