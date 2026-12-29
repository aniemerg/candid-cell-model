"""UPB-O14657-Q5JTV8. LAP1 is the second torsin activator, and
torsinB the second substrate, so the two activators and the two
torsins draw on each other's pools.

PMID 15147511 (Goodchild and Dauer 2005, PNAS): torsinA binds a
conserved luminal domain shared by LAP1 (TOR1AIP1) and a novel ER
protein, later named LULL1. PMID 24275647 (Rose et al. 2014, J Biol
Chem): a conserved aromatic motif at the C terminus of torsinB binds
LULL1, and mutating it perturbs LULL1 binding and reduces ATPase
activity, so torsinB is an activator substrate as torsinA is. PMID
20015956 (Jungwirth et al. 2010) finds all four mammalian torsins to
be ER-resident glycoproteins with torsinB widely expressed.

l11_lull1 activates ER torsinA at LULL1 and says it stops before LAP1
engagement. Coded here is that arm and its partner: LAP1 at the inner
nuclear membrane activates torsinA or torsinB, and LULL1 activates
torsinB, each with the component, the one-activator-position
assumption and the rates that module defines. LAP1-activated torsinA
joins the mobile luminal and inner-membrane pools l11_lull1 already
counts, since the luminal space is continuous there.

What other mechanisms see: LAP1 competes with LULL1 for the shared ER
torsinA pool, torsinB competes with torsinA for both activators, and
each cycle spends one ER ATP and returns ADP and phosphate through
the existing pools. Both new pools carry their own policies.

Assumed: equal affinity and equal turnover for the four combinations,
since no comparison is mapped to rates here, and the same 0.5/T
transit for torsinB. Not coded: LAP1's transmembrane anchoring, which
would hold it at the inner membrane rather than let it diffuse, and
the reorganization of the ER into double-membrane structures that a
dominant-negative torsinB provokes in PMID 24275647, which is not a
stock of this cell. Hepatocyte TOR1B half-lives 57.588 and 56.826 h
(PMID 29449567, Data 2 row 5007) are whole-cell values, not mapped to
T; the assumed free lifetime below is borrowed from l11_lull1
instead. Both new proteins are absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import adp_er, atp_er
from runs.contributions.l11_lull1 import TorsinRelease, inner, lull, mobile, torsin
from runs.contributions.l11_slc37a4 import pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActivatorRelease(TorsinRelease):
    source = (
        "PMIDs 15147511 and 24275647. Keep the l11_lull1 assumptions "
        "and rates unchanged: one activator position per ATP-loaded "
        "subunit, 1/(U\u00b2 T) capture, 1/T hydrolysis and 0.5/T transit, "
        "with oligomer disassembly lumped in. Equal affinity and "
        "turnover for both activators on both torsins is assumed, not "
        "measured."
    )


lap1 = cell.stock(cytosol, "inm_tor1aip1", U)
torsinb = cell.stock(cytosol, "er_torsinb", U)
mobile_b = cell.stock(cytosol, "mobile_luminal_torsinb", U)
inner_b = cell.stock(cytosol, "inm_torsinb", U)
occupied = {
    name: cell.stock(cytosol, name, U) for name in (
        "lap1_torsina_atp", "lap1_torsinb_atp", "er_lull1_torsinb_atp",
    )
}
routes = (
    ("lap1_torsina_atp", lap1, torsin, mobile, inner, "l02_lap1_torsina"),
    ("lap1_torsinb_atp", lap1, torsinb, mobile_b, inner_b, "l02_lap1_torsinb"),
    ("er_lull1_torsinb_atp", lull, torsinb, mobile_b, inner_b, "l02_lull1_torsinb"),
)
parts: tuple[Component, ...] = (
    Access(pool=lap1).named("l02_inm_lap1_access"),
    Access(pool=torsinb).named("l02_er_torsinb_access"),
    Access(pool=mobile_b).named("l02_mobile_torsinb_access"),
    *(ActivatorRelease(activator=activator, enzyme=enzyme, occupied=occupied[key],
                       mobile=out, arrived=site, atp=atp_er, adp=adp_er,
                       phosphate=pi).named(label)
      for key, activator, enzyme, out, site, label in routes),
    synthesis(lap1, 0 * U / T, source="Optional inner-membrane LAP1 cohort. Assumed."),
    synthesis(torsinb, 0 * U / T, source="Optional ER torsinB cohort. Assumed."),
    degradation(lap1, 0.1 / T, source="Borrow the l11_lull1 free lifetime of 10 T."),
    degradation(torsinb, 0.1 / T, source="Borrow the l11_lull1 free lifetime of 10 T."),
)
# Each occupied state counts one activator, one torsin and one ATP.
# Vary LAP1 at matched LULL1 and compare inner-membrane torsinA with
# torsinB, and the ER ATP spent by both.
start: dict[Stock, Quantity] = {
    lap1: 0 * U, torsinb: 0 * U, mobile_b: 0 * U, inner_b: 0 * U,
    **{s: 0 * U for s in occupied.values()},
}
