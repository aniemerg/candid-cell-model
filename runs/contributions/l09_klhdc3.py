"""CRL2-KLHDC3 assembles on shared elongins and CUL2 and removes p14ARF.

Complex Portal CPX-2228 (ECO:0005547, inferred): RBX1 P62877, CUL2
Q13617, ELOC Q15369, ELOB Q15370 and KLHDC3 Q9BQ90, copy numbers
unresolved. PMID 34743205 (cultured human cancer cells): the
CRL2-KLHDC3 ligase promotes ubiquitination and degradation of
p14ARF. PMID 27222660 and PMID 22649776 review the Elongin B:C
bridge between a BC-box receptor and CUL2:RBX1. No rate is reported.

The cell had no KLHDC3. Build it as l09_klhdc2 builds its paralog,
in the nucleus where the p14ARF stock of l09_arf lives, an assumed
location. One optional KLHDC3 takes one mobile ELOB:ELOC pair of
l04_elob, then one competent CUL2:RBX1 core of l09_vhl. Both steps
reverse while the ligase is idle. The assembled ligase docks one
p14ARF, spends one nuclear donor package and leaves. Tagged ARF
takes a nuclear proteasome slot and ends as peptide equivalents.

What limits: with KLHDC3 supplied, the scarcer of two shared parts.
The elongin pair is contested by FEM1A, FEM1B, FEM1C, KLHDC10,
APPBP2, LRR1, KLHDC2, the CRL5 adaptors and elongin A. The
competent core is contested by VHL on hydroxylated HIF2A and by
KLHDC2, and is zero unless supplied, so by default the core limits.
The product to follow is p14ARF itself. l09_arf reads it to raise
SUMO1-MDM2, so less ARF means less SUMO moved onto MDM2 and more
charged UBC9 left for NAB1 and other clients. The paper's link from
ARF loss to NRF2 targets and ferroptosis is not built. Silent
without KLHDC3, a core pulse and ARF.

Compare SUMO1-MDM2 and ARF at equal p14ARF message across KLHDC3 and
core supply, and tagged HIF2A across KLHDC3. Count KLHDC3 and one
elongin pair in module, ligase and held, CUL2:RBX1 in ligase and
held, ARF in held, tagged, busy and peptides. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_arf import arf
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_vhl import core
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Klhdc3Assembly(ElonginExchange):
    source = (
        "CPX-2228, PMID 27222660. Assumed, the l04_elob values on "
        "both steps as in l09_klhdc2: 1/(U T) pairing and 2 T mean "
        "release. Rapid nucleocytosolic exchange of the elongin pair."
    )


class ArfRecognition(PerRecognition):
    source = (
        "PMID 34743205. Assumed, the PER1 values of l09_btrc: "
        "1/(U T) encounter, 0.5/T escape and 1/(U T) transfer at "
        "unit nuclear donor. One package per ARF, chain pooled."
    )


class ArfDelivery(Delivery):
    source = "Assumed. Borrow the shared 0.5/(U T) encounter with nuclear proteasome slots."


class ArfLoss(Process):
    source = "Borrow the 0.75/T completion of l09_turnover. Peptides in parent equivalents."


adaptor, module, ligase, held, tagged, busy, products = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_klhdc3", "klhdc3_elob_eloc", "assembled_crl2_klhdc3", "klhdc3_p14arf",
        "tagged_p14arf", "proteasome_p14arf", "p14arf_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    synthesis(adaptor, 0 * U / T, source="Optional KLHDC3 input. No Translation makes it yet."),
    degradation(adaptor, 0.1 / T, source="Assume 10 T free lifetime, protected once in a module."),
    Klhdc3Assembly(pair=pair, partner=adaptor, complexed=module).named("l09_klhdc3_elobc"),
    Klhdc3Assembly(pair=module, partner=core, complexed=ligase).named("l09_klhdc3_cul2"),
    *(Access(pool=pool).named("l09_klhdc3_" + label + "_access")
      for pool, label in ((adaptor, "adaptor"), (module, "module"), (ligase, "ligase"))),
    ArfRecognition(ligase=ligase, client=arf, bound=held, package=nuclear_donor,
                   tagged=tagged).named("l09_klhdc3_arf_recognition"),
    ArfDelivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("l09_deliver_p14arf"),
    ArfLoss(bound=busy, free=nuclear_slots, products=products).named("l09_process_p14arf"),
)
# The core keeps the supply, 0.1/T loss and policy already published for it
# (l09_vhl, l09_klhdc2). The CUL2 hepatocyte half-lives of 79.0 and 66.0 h
# (PMID 29449567) are not applied here, so that loss keeps one owner.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
