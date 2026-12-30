"""Q9NP50. SINHCAF (FAM60A) completes a SIN3A-HDAC1 unit into a repressive set.

GO:0070822, PMID 22984288 (quantitative proteomics): FAM60A's main
partners are Sin3 complex subunits and it sits in active HDAC
complexes. PMID 22865885 (U2OS): FAM60A binds SIN3-HDAC, peaks in G1
and S, occupies the cyclin D1 promoter then, and its depletion raises
promoter acetylation and cyclin D1 message and protein.

The FAM60A-bearing set already exists as l07_sin3a.complex_free with
a lumped effective supply. Here the subunit becomes its own nuclear
stock. One free SINHCAF joins one l07_suds3 SIN3A-HDAC1 pair, whose
HDAC1 came from the shared free pool, and the product is one
complex_free set. Its readers respond: CCND1 corepression through
HINT1, MNT promoter retention, ES promoter docking and erasure. The
same pairs are withheld from SUDS3 dimers. Compare those across
SINHCAF supply at fixed scaffold and HDAC1. For the depletion case of
PMID 22865885 set the l07_sin3a effective supply to zero, since that
rate absorbs FAM60A made and assembled outside this route.

Each set made here counts one SIN3A, one HDAC1 and one SINHCAF, and
the l07_sin3a loss of free sets retires all three. Supply is an input
standing for the G1 and S rise. No cell-cycle clock is read and no
TGF-beta target gene is assigned. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_sin3a import complex_free
from runs.contributions.l07_suds3 import pair
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SinhcafIncorporation(Component):
    source = (
        "PMID 22984288 and 22865885 place FAM60A in SIN3-HDAC1 "
        "assemblies without a stoichiometry or rate. Assumed: one "
        "subunit per SIN3A-HDAC1 unit, 1/(U T) encounters as for the "
        "l07_suds3 contacts, and stable incorporation over the pulse. "
        "Release is left out so the default complex_free cohort does "
        "not shed subunits it was never counted as holding."
    )
    subunit: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * subunit * core,
                 per_cycle=[spend(1, subunit), spend(1, core), form(1, complete)],
                 publish_extent=True)


free = cell.stock(nucleus, "nuclear_free_sinhcaf", U)
# The pair keeps its l07_suds3 policy and complex_free its l07_sin3a
# docking policy. Joining and loss draw on the free subunit together.
parts: tuple[Component, ...] = (
    SinhcafIncorporation(subunit=free, core=pair, complete=complex_free).named(
        "l08b_sinhcaf_incorporation"),
    Access(pool=free).named("l08b_sinhcaf_free_access"),
    synthesis(free, 0 * U / T, source="Optional G1 and S supply, no message modeled."),
    degradation(free, 0.25 / T, source=(
        "PMID 22865885 reports cell-cycle fluctuation without a "
        "half-life. Assume 4 T for the unincorporated subunit.")),
)
start: dict[Stock, Quantity] = {free: 0 * U}


# SINHCAF (UniProt Q9NP50, GO:0070822) supplies the nucleus pool read by
# SinhcafIncorporation.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SINHCAF", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
