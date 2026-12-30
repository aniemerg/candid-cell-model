"""A ManNAc-6-P pulse competes with ATP regeneration for PEP.

One phosphate leaves at condensation and the other at hydrolysis. Count
the precursor cohort across ManNAc-6-P, Neu5Ac-9-P and free Neu5Ac.
CMP activation, Golgi entry and transfer to acceptors remain downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.bridge_supply import assemble_supply
from runs.contributions.l12_mpi import six
from runs.contributions.l10_pyruvate import pep
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


# Both readers use one set of affinities and one capacity. Saturating
# one sugar displaces the other. PEP use remains subject to the original
# common allocation with pyruvate kinase. The two products stay distinct.
_NANS_SOURCE = (
    "Q9NR45 RHEA:80835 and RHEA:49200. PMC1479744 Table 2, recombinant "
    "wild-type human NANS, pH 7.5 and saturating PEP. Apparent Km 1.04 mM "
    "for ManNAc-6-P and 2.62 mM for Man-6-P. Turnover 1.31 and 0.67 "
    "per minute respectively. Transfer the ratio only, at 1 mM/U. "
    "Assume independent PEP saturation and competition between sugars. "
    "Assume a PEP scale of 1 mM. "
    "Assume 1/T per active chain with saturating ManNAc-6-P and PEP. "
    "Treat active abundance as chain equivalents without assigning "
    "a quaternary structure or inferring active fraction from total protein."
)
_PEP_MM = 1
_NANS_CEILING = (1) / T


def nans_request(enzyme, acetylated, mannose, pep_amount, *, kdn):
    """Allocate a single active population between the two sugars."""
    a = acetylated / (1.04 * U)
    b = mannose / (2.62 * U)
    p = pep_amount / (_PEP_MM * U)
    denominator = (1 + p) * (1 + a + b)
    numerator = (0.67 / 1.31) * b if kdn else a
    return enzyme * _NANS_CEILING * p * numerator / denominator


class SialicPrecursor(Component):
    source = (
        _NANS_SOURCE
        + " Q8TBE9 PMID 16237198 supports a distinct human phosphatase. "
        "Use sequential water-dependent steps with water buffered. "
        "Assume 1/T hydrolysis at unit phosphatase and 2/T shared PEP "
        "mobilization for concurrent pyruvate kinase and NANS demands."
    )
    competitor: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(
        rate=nans_request(synthase, substrate, competitor, donor, kdn=False),
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, intermediate), form(1, phosphate)],
        publish_extent=True,
    )
    free = cycle(rate=hydrolysis * phosphatase * intermediate,
                 per_cycle=[spend(1, intermediate), form(1, product), form(1, phosphate)],
                 publish_extent=True)


nans = cell.stock(cytosol, "active_nans", U)
nanp = cell.stock(cytosol, "active_nanp", U)
mannac6p = cell.stock(cytosol, "mannac_6p", U)
neu9p = cell.stock(cytosol, "neu5ac_9p", U)
neu5ac = cell.stock(cytosol, "neu5ac", U)
path = SialicPrecursor(synthase=nans, phosphatase=nanp, substrate=mannac6p, competitor=six,
                       donor=pep, intermediate=neu9p, product=neu5ac, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    path,
    *(rule for catalyst in (nans, nanp) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {nans: 1 * U, nanp: 1 * U, mannac6p: 0 * U, neu9p: 0 * U, neu5ac: 0 * U}


# Human NANP, UniProtKB 2026_04 Q8TBE9. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q8TBE9, RHEA:80839, PDB 2W4M biological assembly 1 assigned by the authors.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
nanp_assembly, expression_birth = assemble_supply(
    parts, "NANP", nanp, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="NANP precursor loss is illustrative. PDB 2W4M supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)


# One NANS birth for both reactions. In detailed expression assume rapid
# maturation of a cytosolic chain. Preserve the mature stock, original
# degradation, first PEP allocation and the independent NANP assembly.
expression_birth_nans = expression_sources.replace_supply(
    parts, "NANS", nans, route="rapid", existing_message=True,
)
parts = expression_birth_nans.parts
start.update(expression_birth_nans.start)
