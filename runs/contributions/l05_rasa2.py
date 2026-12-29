"""Q15283 RASA2 (GAP1m). PIP3 brings this Ras GAP to the membrane.

Lockyer et al. 1999 (Curr Biol 9:265; transfected cells and lipid
binding): the GAP1m PH domain binds phosphatidylinositol
3,4,5-trisphosphate, and GAP1m moves from the cytosol to the plasma
membrane when PI 3-kinase is active. Its relative GAP1 IP4BP (RASA3,
l08_rasa3) is on the membrane constitutively. GO:0005096 TAS
(PMID 8812506) records the Ras GAP activity.

Recruited partner: one surface PIP3 (l06_tek pool) per RASA2. Only the
membrane form reaches membrane HRAS-GTP (l06_hras) and resets it, with
one phosphate released and the GAP retained. Cytosolic RASA2 is given
no access, the limiting case of the translocation result. Second step
affected, twice: HRAS-GTP left for its effectors falls after a PIP3
pulse, a PI 3-kinase to Ras brake, and each PIP3 on RASA2 is absent
from AKT1, SIN1, ARAP1 and the PIP3 phosphatases while held.

Partner to verify: Ins(1,3,4,5)P4. GAP1m binds it in vitro through the
same PH domain (Curr Biol 7:1007, 1997). It is the soluble headgroup of
PIP3, so one site is assumed to take one or the other. RASA2 holding
IP4 (l12_itpkb pool) stays cytosolic and inactive on Ras. That
competition is an inference from a shared site, not a measured effect.

No copy number was supplied for RASA2. The RASA3 scale of 0.3 U is
borrowed. Without PIP3 the GAP stays cytosolic and nothing is reset.
Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import off as ras_off, on as ras_on
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipidRecruitedGap(Component):
    source = (
        "Q15283, Curr Biol 9:265 and 7:1007. No affinity or GAP rate "
        "is converted. Borrowed from l08_rasa3: 1/(U T) capture and "
        "the 1/(U T) dilute GAP scale at unit membrane GAP. Assumed: "
        "2 T residence on PIP3 and on IP4, with neither favored. Each "
        "HRAS keeps its GDP. Water buffered."
    )
    soluble: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    headgroup: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    ras_gtp: Stock = reads_amount(U)
    ras_gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * soluble * lipid,
                 per_cycle=[move(1, soluble, docked), spend(1, lipid)], publish_extent=True)
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, soluble), form(1, lipid)])
    mask = cycle(rate=capture * soluble * headgroup,
                 per_cycle=[move(1, soluble, masked), spend(1, headgroup)])
    unmask = cycle(rate=escape * masked,
                   per_cycle=[move(1, masked, soluble), form(1, headgroup)])
    reset = cycle(rate=activity * docked * ras_gtp,
                  per_cycle=[move(1, ras_gtp, ras_gdp), form(1, pi)], publish_extent=True)


soluble, docked, masked = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("cytosolic_rasa2", "membrane_rasa2_pi345p3", "cytosolic_rasa2_ins1345p4")
)
route = LipidRecruitedGap(
    soluble=soluble, lipid=pip3, docked=docked, headgroup=ip4, masked=masked,
    ras_gtp=ras_on, ras_gdp=ras_off, pi=phosphate_c,
).named("l05b_rasa2_pip3_gap")
parts: tuple[Component, ...] = (
    route,
    # No RASA2 translation is modeled. The supply absorbs expression and folding.
    synthesis(soluble, 0.03 * U / T, source="Assumed supply balancing loss at 0.3 U, the borrowed RASA3 scale."),
    degradation(soluble, 0.1 / T, source="Assume 10 T lifetime of free RASA2. Bound forms are protected."),
    Access(pool=soluble).named("l05b_rasa2_access"),
)
start: dict[Stock, Quantity] = {soluble: 0.3 * U, docked: 0 * U, masked: 0 * U}
