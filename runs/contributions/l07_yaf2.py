"""Conditional YAF2 assembly with mixed CK2 on an AUTS2-RING1-PCGF3 core.

R03 CPX-2289 (ECO:0005547, inferred) includes CPX-2437. PMID 25519132
supports p300 recruitment and suppression of ligase activity by CK2 in
PRC1-AUTS2. Mouse ESC co-IP (doi:10.1038/s41467-023-42507-9) motivates a
finite pool of YAF2 in PRC1. Transfer both observations to this human
RING1A variant as hypotheses. No intrinsic H2A ligase flux is assigned.

Compare 0.5 U each core and YAF2 with or without 0.5 U mixed CK2.
Default no pulse. Treat all as closed preassembled partner sets with
one functional unit apiece. The (0) stoichiometries remain unresolved.
During this short interval assume stable assembly but reversible p300
recruitment. CK2 association denotes an already suppressed configuration,
without modeling phosphorylation or inferring a phosphorylation rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_auts2 as a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus, unmarked, acetylated


class VariantAssembly(Component):
    source = "CPX-2289. Lump successive partner capture on a 1 T scale at unit inputs."
    available: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ck2: Stock = reads_amount(U)
    variant: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=assembly * available * partner * ck2,
        per_cycle=[spend(1, available), spend(1, partner), spend(1, ck2), form(1, variant)],
        publish_extent=True,
    )


class Yaf2Recruitment(Component):
    source = "CPX-2289. Match the RYBP route and use its existing p300 access policy."
    available: Stock = reads_amount(U)
    complex_site: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * available * complex_site,
        per_cycle=[spend(1, available), spend(1, complex_site), form(1, recruited)],
    )
    detach = cycle(
        rate=release * recruited,
        per_cycle=[spend(1, recruited), form(1, available), form(1, complex_site)],
    )


core = cell.stock(nucleus, "auts2_ring1_pcgf3", U)
yaf2 = cell.stock(nucleus, "free_yaf2", U)
mixed_ck2 = cell.stock(nucleus, "ck2_a1_a2_sets", U)
assembled = cell.stock(nucleus, "auts2_yaf2_mixed_ck2_sites", U)
bound = cell.stock(nucleus, "auts2_yaf2_mixed_ck2_p300", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, yaf2, mixed_ck2, assembled, bound)}
assembly = VariantAssembly(available=core, partner=yaf2, ck2=mixed_ck2, variant=assembled)
recruitment = Yaf2Recruitment(available=a.p300, complex_site=assembled, recruited=bound)
writer = a.Auts2Acetylation(
    catalyst=bound, available=unmarked, product=acetylated,
).named("yaf2_p300")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=core).named("auts2_core_access"),
    RemodelerAccess(pool=yaf2).named("yaf2_access"),
    RemodelerAccess(pool=mixed_ck2).named("mixed_ck2_access"),
    assembly, recruitment, writer,
)


def activating_variant(
    accession: str, scaffold: Stock, partner: Stock, kinase_set: Stock,
    vacant: Stock, occupied: Stock,
) -> tuple[Component, ...]:
    """One stable CK2-containing cohort with the same p300 access and rates."""
    return (
        VariantAssembly(
            available=scaffold, partner=partner, ck2=kinase_set, variant=vacant,
        ).named("assemble_" + accession),
        Yaf2Recruitment(
            available=a.p300, complex_site=vacant, recruited=occupied,
        ).named("capture_" + accession),
        a.Auts2Acetylation(
            catalyst=occupied, available=unmarked, product=acetylated,
        ).named("write_" + accession),
    )
