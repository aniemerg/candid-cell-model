"""Conditional cone response to secreted short NXNL1 (RdCVF).
Keep rod production outside the cell and exclude intracellular RdCVFL.
Compare glucose availability for hexokinase and stomatin occupancy
at fixed total surface GLUT1. Count one carrier and one basigin-1
per binary or ternary unit and conserve intracellular plus outside
glucose during transport alone.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_glut1 import ConstitutiveGlucose, carrier, outside, glucose
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConeContact(SkaPairing):
    source = (
        "Q96CM4 PMID 25957687 photoreceptor studies. RdCVF binds "
        "BSG1 which associates with GLUT1. Assume a preassembled "
        "receptor-carrier pair before ligand capture. One of each "
        "with 1/(U T) association and 0.5/T release. Distinct from "
        "the shorter basigin isoform. Protect paired surface GLUT1 "
        "until release during this short pulse."
    )


class ConeTransport(ConstitutiveGlucose):
    source = (
        "PMID 25957687 reports increased glucose uptake. Assume "
        "unchanged basal 1/T on BSG1 binding and 1.5/T after ligand "
        "capture, equal directional scaling to preserve equilibrium "
        "and inherited erythrocyte 6.6 mM midpoint at 5 mM/U."
    )


bsg1, ligand, binary, ternary = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cone_surface_bsg1", "outside_rdcvf", "bsg1_glut1", "rdcvf_bsg1_glut1",
))
parts: tuple[Component, ...] = (
    ConeContact(first=bsg1, second=carrier, pair=binary).named("bsg1_carrier_capture"),
    ConeContact(first=binary, second=ligand, pair=ternary).named("rdcvf_capture"),
    Access(pool=binary).named("bsg1_glut1_access"),
    ConeTransport(carrier=binary, outside=outside, inside=glucose).named("bsg1_exchange"),
    ConeTransport(carrier=ternary, outside=outside, inside=glucose,
                  turnover=1.5 / T).named("rdcvf_exchange"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
