"""MAR07134. Compare serine available to SHMT1 and alanine returned
via SCLY during a finite hepatic selenohomocysteine pulse. One C4
plus one C3 yields a C7 intermediate. Cleavage restores C4 as
2-oxobutyrate, with one free Sec and one ammonium. Preserve one
selenium equivalent through SCLY, without charging a tRNA directly.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_cbs import SerineCondensation, active, serine, feedback_sam, feedback_sah
from runs.contributions.l06_cth import Cleavage, cth, ketoacid, ammonium
from runs.contributions.l06_scly import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SeleniumCondensation(SerineCondensation):
    source = (
        "PMID 6456763 rat liver CBS reaction at 69% of cystathionine "
        "synthesis rate. Borrow as a multiplier on 1/T in the low "
        "sulfur-substrate regime. Retain human CBS reference midpoints "
        "1.41 and 1.04 U as approximations for this substrate pair."
    )


class SeleniumCleavage(Cleavage):
    source = (
        "PMID 6456763 rat liver CTH elimination about threefold faster "
        "than sulfur analog. Assume 3/T at saturation and inherited "
        "0.5 U midpoint. Model measured cleavage only. Reverse synthesis "
        "from free Sec, ammonia and ketoacid unverified. Water buffered."
    )


precursor = cell.stock(cytosol, "selenohomocysteine", U)
intermediate = cell.stock(cytosol, "selenocystathionine", U)
parts: tuple[Component, ...] = (
    # Bind the same CBS inputs. Preserve the earlier selenium rate law
    # until regulation of the alternate reaction is established.
    SeleniumCondensation(sam=feedback_sam, sah=feedback_sah, sam_gain=1, sah_gain=1,
                         active=active, serine=serine, hcy=precursor,
                         product=intermediate, turnover=0.69 / T),
    SeleniumCleavage(enzyme=cth, substrate=intermediate, cysteine=free,
                     ketoacid=ketoacid, ammonium=ammonium, turnover=3 / T),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, intermediate: 0 * U}

parts = (*parts, *shared_draws(precursor))
