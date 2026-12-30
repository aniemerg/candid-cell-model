"""UPB-Q92859-Q96B86. The RGMa-occupied neogenin contact recruits
UNC5B and LARG, and the armed complex acts as a RhoA exchange factor.

PMID 19273616 (Hata et al. 2009, J Cell Biol; neuronal cells and
binding assays): RGMa binding its receptor neogenin induces RhoA
activation and growth cone collapse; Unc5B interacts with neogenin as
a coreceptor for RGMa; LARG associates with Unc5B to transduce the
RhoA signal; and FAK is involved in RGMa-induced tyrosine
phosphorylation of LARG as well as in RhoA activation. PMID 19458235
(Endo and Yamashita 2009) gives the parallel Ras arm through p120GAP,
which is not coded: this cell has no p120GAP or FAK Tyr-397 state to
act on, so that arm is unknown here, not absent.

Coded here: the tip_neo1_ntn1_rgma contact of l11_rgma takes one
surface UNC5B, the pair takes one LARG, and active FAK/SRC of
l12_met_pxn marks the bound LARG with one ATP. While marked, the
complex supplies one active RhoA exchange unit to the rhoa_active_gef
pool of l02_arhgap18, which converts prenylated RhoA-GDP to RhoA-GTP
there and so raises DIAPH1-dependent actin growth. Losing the mark
spends that unit again.

The exchange unit is an activity proxy, not extra protein: LARG is
counted once, inside the complex, and the gef pool counts armed
complexes. RhoSwitch reads that pool without consuming it, so each
armed complex contributes for as long as it is marked.

What other mechanisms see: an occupied contact is not available to
become the RGMA trimer cluster of l11_rgma, and active FAK/SRC spent
here is shared with the paxillin, BCAR1 and CSK routes that read the
same pool. Assumed: one of each partner per complex, 1/(U T)
encounters with 2 T residence as l11_rgma and l12_neo1_motor use, the
l12_met_pxn relay form for the FAK step with its 1 U half-scale, and
a 1 T mark lifetime with phosphatases lumped. Growth cone collapse is
the published readout and is not a stock. UNC5B and LARG are
conditional pools at zero, so nothing changes without them.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import gef
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_rgma import contact
from runs.contributions.l12_met_pxn import enzyme, reaction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreceptorContact(SkaPairing):
    source = (
        "PMID 19273616 Unc5B as a coreceptor with neogenin and LARG "
        "association with Unc5B. Assume one partner per contact, "
        "1/(U T) encounter and 2 T residence, the values l11_rgma and "
        "l12_neo1_motor use for their own contacts. No affinity given."
    )


class GefArming(Component):
    source = (
        "PMID 19273616 FAK-dependent LARG tyrosine phosphorylation and "
        "RhoA activation. Borrow the l12_met_pxn relay rate and its "
        "1 U half-scale for the FAK step, one ATP per mark, and assume "
        "a 1 T mark lifetime with phosphatases lumped. One exchange "
        "unit stands for the activity of the marked LARG in the "
        "complex, so it is formed and spent with the mark, not with "
        "any new protein."
    )
    loaded: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    armed: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    mark = cycle(
        # Unlike the paxillin relay, loaded is itself the client.
        # Borrow its coefficient at a 1 U reference client concentration.
        rate=reaction.activity * (1 * U) * kinase * loaded * atp / (reaction.half + loaded),
        per_cycle=[move(1, loaded, armed), move(1, atp, adp), form(1, exchange)],
        publish_extent=True,
    )
    reset = cycle(rate=off * armed,
                  per_cycle=[move(1, armed, loaded), spend(1, exchange)])


unc5b, larg, pair, loaded, armed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_unc5b", "available_arhgef12", "neo1_ntn1_rgma_unc5b",
    "neo1_ntn1_rgma_unc5b_arhgef12", "neo1_rgma_unc5b_arhgef12_py",
))
parts: tuple[Component, ...] = (
    Access(pool=unc5b).named("l02_surface_unc5b_access"),
    Access(pool=larg).named("l02_arhgef12_access"),
    Access(pool=pair).named("l02_rgma_unc5b_access"),
    Access(pool=loaded).named("l02_rgma_unc5b_larg_access"),
    CoreceptorContact(first=contact, second=unc5b, pair=pair).named("l02_rgma_unc5b_contact"),
    CoreceptorContact(first=pair, second=larg, pair=loaded).named("l02_unc5b_larg_contact"),
    GefArming(loaded=loaded, kinase=enzyme, armed=armed, exchange=gef,
              atp=atp_c, adp=adp_c).named("l02_rgma_larg_arming"),
    synthesis(unc5b, 0 * U / T, source="Conditional surface UNC5B cohort. Assumed."),
    synthesis(larg, 0 * U / T, source="Conditional cytosolic LARG cohort. Assumed."),
    degradation(unc5b, 0.05 / T, source="Assume a 20 T surface lifetime. Not measured."),
    degradation(larg, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Pair, loaded and armed each count one contact with its NEO1, NTN1 and
# RGMA; loaded and armed also one UNC5B and one LARG, and armed one
# phosphate. Vary UNC5B and LARG at matched FAK and compare RhoA-GTP
# and the RGMA trimer cluster.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
