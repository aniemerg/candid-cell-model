"""P17342. At matched ANP, BNP and CNP vary surface NPR3 and compare
the hormone left for NPR1 and NPR2 with their cGMP output. NPR3 has
no cyclase domain. It captures a hormone, carries it inside, gives it
up for breakdown and returns to the surface. One hormone per receptor
dimer. Surface-held hormone counts in its own ANP, BNP or CNP total.
After entry the three are counted together, first inside with their
receptor and then as degraded peptide equivalents. No amino acid
return is assigned. The Gi branch of the short tail is left out, not
set to zero. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_npr2 import peptide as cnp
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_corin import bnp
from runs.contributions.l05_nppa import anp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClearanceCapture(TransContact):
    source = (
        "UniProt P17342, similar affinities for ANP, BNP and CNP. "
        "PMID 1660465 (Bennett 1991, receptor ectodomain fusions) "
        "hormone binding by the three human receptors. PMID 11533490 "
        "(He 2001, crystal structure with CNP) one hormone per NPR3 "
        "dimer, the measured stoichiometry used here. No rate is "
        "taken from these. Assumed equal 1/(U T) capture and 2 T "
        "residence for all three as the null, from the borrowed "
        "contact class. A lower BNP affinity is reported elsewhere "
        "and can replace the null."
    )


class ClearanceEntry(Component):
    source = (
        "Nussenzveig 1990 J Biol Chem 265:20952 (cultured cells, as "
        "recalled, not re-read here) constitutive endocytosis of the "
        "clearance receptor with its hormone. Borrowed 1 T entry from "
        "the CRHR2 recycling scale in l11_ucn."
    )
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(1 / T, nonnegative=True)
    enter = flow(source=occupied, target=internal, rate=uptake * occupied, publish_total=True)


class ClearanceReturn(Component):
    source = (
        "Same study: lysosomal hydrolysis of the hormone and return "
        "of the receptor. Borrowed 0.4/T surface return from l11_ucn. "
        "Sorting, acidification and the protease are lumped into "
        "this one step, and the receptor is retained."
    )
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    degraded: Stock = reads_amount(U)
    recycling = parameter(0.4 / T, nonnegative=True)
    return_site = cycle(rate=recycling * internal,
                        per_cycle=[move(1, internal, surface), form(1, degraded)], publish_extent=True)


# Owned here: the NPR3 dimer states and the degraded peptide count. The
# three hormones keep their owners and policies (mature_anp_outside_access
# in l05_nppa, outside_cnp_access in l01_npr2). BNP has no other consumer.
surface, with_anp, with_bnp, with_cnp, internal, degraded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_npr3_dimer", "anp_npr3", "bnp_npr3", "cnp_npr3",
        "internal_npr3_natriuretic_peptide", "degraded_natriuretic_peptide",
    )
)
_routes = ((anp, with_anp, "anp"), (bnp, with_bnp, "bnp"), (cnp, with_cnp, "cnp"))
parts: tuple[Component, ...] = (
    *(ClearanceCapture(receptor=surface, sites=hormone, occupied=bound).named("l06_npr3_" + label + "_capture")
      for hormone, bound, label in _routes),
    *(ClearanceEntry(occupied=bound, internal=internal).named("l06_npr3_" + label + "_entry")
      for _, bound, label in _routes),
    ClearanceReturn(internal=internal, surface=surface, degraded=degraded).named("l06_npr3_return"),
    Access(pool=surface).named("l06_npr3_surface_access"),
    *(Access(pool=bound).named("l06_npr3_" + label + "_bound_access") for _, bound, label in _routes),
    synthesis(surface, 0 * U / T, source="Optional NPR3 surface supply. No Translation makes it yet."),
    degradation(surface, 0.1 / T, source="Borrow NPR1 and NPR2 10 T free surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
