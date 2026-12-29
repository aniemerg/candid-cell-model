"""DEK binds the AP-2alpha homodimer and strengthens its promoter contact.

Reactome R-HSA-8869580 (release 99, nucleoplasm): DEK binds TFAP2A
homodimers. Campillos et al. 2003 (Nucleic Acids Res 31:1571, PMID
12595566): DEK bound AP-2alpha by affinity chromatography and in
cultured cells, stimulated AP-2alpha transactivation of an APOE
promoter reporter, and gel shifts suggested that DEK enhances
AP-2alpha DNA binding. No affinity or fold change is in the abstract.

First DEK stock. Nuclear free DEK is declared here with its one
supply and one loss. Niu et al. (PMID 35579278) estimate 1.03e5
copies per primary human hepatocyte and Mathieson et al. (PMID
29449567) half-lives of 78 and 96 h in non-dividing hepatocytes.
Neither is mapped to U or T: the pool is held near 1 U by an assumed
balanced 0.1 U/T supply and 0.1/T loss of the free form, which
absorb translation, import and all chromatin-bound DEK.

Model. DEK pairs reversibly with the AP-2alpha homodimer of
l07_tfap2a, conditional on AP-2alpha supply, which is zero by
default. The DEK-bound dimer binds the AP-2 site of the TGFA
promoter (l07_tfap2a_tgfa) at twice the encounter rate of the bare
dimer, and the occupied site writes the existing TGFA message at the
same share. The APOE promoter of the measurement has no stock, so
the TGFA site, the AP-2 site with a followed product, stands in.

What limits. AP-2alpha dimer is the scarce partner: with 1 U DEK
about two thirds of the dimer is DEK-bound at matched residence, so
TGFA occupancy, message and post-Golgi TGF-alpha rise for the same
AP-2alpha supply. Dimer held by DEK is withdrawn from the RB1 and
CDH1 footprint, the CGA and ESR1 sites, KCTD15 and SUMO handling.
Both dimer forms share the vacant TGFA site. Sum dek_tfap2a_dimer
and tgfa_tfap2a_dimer_dek into DEK and dimer totals.

Assumed. One DEK per dimer, 1/(U T) contact and 2 T residence. The
twofold encounter is a direction from the gel shifts, not a
measured ratio. DEK stays on the dimer at the promoter. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_tfap2a_tgfa as tgfa, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_tfap2a import dimer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DekPairing(NucleosomeContact):
    source = (
        "R-HSA-8869580; PMID 12595566: DEK interacts with AP-2alpha in "
        "vitro and in cells. Assume one DEK per homodimer, 1/(U T) "
        "contact and 2 T residence. No measured affinity."
    )


class DekAp2Site(tgfa.Ap2Site):
    source = (
        "PMID 12595566: gel shifts suggest DEK enhances AP-2alpha DNA "
        "binding. Assume twice the open-dependent 1/(U T) encounter of "
        "the bare dimer and the same 2 T residence. Ratio assumed."
    )


class DekAp2Output(tgfa.TgfaOutput):
    source = (
        "PMID 12595566, direction only: DEK stimulates AP-2alpha "
        "transactivation. Sites held by the DEK-bound dimer take the "
        "same l04_mnt completion share as bare-dimer sites."
    )


dek, pair, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_dek", "dek_tfap2a_dimer", "tgfa_tfap2a_dimer_dek",
))
parts: tuple[Component, ...] = (
    synthesis(dek, 0.1 * U / T, source="Assume balanced supply at 1 U free DEK. Copies per cell not mapped to U."),
    degradation(dek, 0.1 / T, source="Assume a 10 T lifetime of free DEK. Measured hours not mapped to T."),
    DekPairing(reader=dek, free=dimer, bound=pair).named("l04_dek_tfap2a_pairing"),
    DekAp2Site(free=pair, vacant=tgfa.vacant, bound=occupied, opened=ac.opened, closed=ac.closed,
               association=2 / (U * T)).named("l04_tgfa_dek_ap2_binding"),
    DekAp2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=occupied, message=tgfa.message).named("l04_tgfa_dek_ap2_output"),
    # Pairing and loss draw free DEK. Separation and promoter binding
    # draw the pair. Both are owned here. The dimer and the vacant TGFA
    # site keep their policies in l07_tfap2a and l07_tfap2a_tgfa.
    Access(pool=dek).named("l04_free_dek_access"),
    Access(pool=pair).named("l04_dek_tfap2a_access"),
)
start: dict[Stock, Quantity] = {dek: 1 * U, pair: 0 * U, occupied: 0 * U}
