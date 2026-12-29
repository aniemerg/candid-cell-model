"""PMID 30158707 endothelial RHOJ palmitoylation and localization.
PMID 24928894 active RHOJ association with GIT1 and PIX recruitment.
Vary membrane-proximal GDP-RHOJ at fixed GLUL and compare palmitoyl-CoA
use and Rac1 exchange. Count one lipid on each localized RHOJ, one
guanine throughout and one GIT1 in the occupied state. Omit deacylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glul import active
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arhgef7 import AdhesionExchange, gef, inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndothelialLocalization(Component):
    source = (
        "Pool GLUL autoacylation and downstream transfer into net "
        "GLUL-dependent localization without assigning a direct donor "
        "intermediate. Assume one palmitate per competent RHOJ and no "
        "appreciable GLUL depletion. Borrow 1 T unit transfer and "
        "permissive exchange, 4 T intrinsic reset as for Rac1."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    retain = cycle(rate=transfer * enzyme * client * donor,
                   per_cycle=[move(1, client, local), move(1, donor, coa)], publish_extent=True)
    load = cycle(rate=exchange * local * gtp,
                 per_cycle=[move(1, local, switched), move(1, gtp, gdp)])
    reset = cycle(rate=off * switched, per_cycle=[move(1, switched, local), form(1, pi)])


class GitPosition(SkaPairing):
    source = ("Assume 1:1 GIT1 capture at 1/(U T) and 2 T residence. "
              "Use occupied scaffold as alternate adhesion cue in "
              "l11_arhgef7 with the same 1 U half-recruitment.")


empty = cell.stock(cytosol, "rhoj_recruited_pix_apo_rac1", U)
client, local, switched, git, position = (
    cell.stock(cytosol, name, U) for name in
    ("rhoj_gdp", "palmitoyl_rhoj_gdp", "palmitoyl_rhoj_gtp", "available_git1", "git1_palm_rhoj_gtp")
)
parts: tuple[Component, ...] = (
    EndothelialLocalization(enzyme=active, client=client, donor=acyl_c, coa=coa, local=local,
                            switched=switched, gtp=gtp, gdp=gdp, pi=phosphate_c),
    GitPosition(first=switched, second=git, pair=position),
    Access(pool=switched).named("palmitoyl_rhoj_access"),
    AdhesionExchange(adhesion=position, available=gef, resting=inactive, empty=empty,
                     active=rac, donor=gtp, released=gdp).named("rhoj_beta_pix"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, local, switched, git, position, empty)}
