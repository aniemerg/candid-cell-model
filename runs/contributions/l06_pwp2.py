"""Free PWP2 competes between turnover and WDR36 capture. The
four-member core supplies l06_tbl3.complement. Include PWP2 in
UTP-B, partial processomes, and later occupied and released SSU sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs import expression_sources
from runs.contributions.l06_tbl3 import complement
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Pwp2Core(Component):
    source = (
        "PMC4288182 human PWP2 pulldown. Borrow yeast UTP-B architecture "
        "doi:10.1038/s41598-017-03034-y to represent a PWP2-WDR36 pair "
        "joining a UTP6-UTP18 module. Treat pairing as reversible until "
        "core formation. Assume 1/(U T) encounters like the TBL3 arm "
        "and 2 T residence. Tissue total half-lives do not set these rates."
    )
    pwp2: Stock = reads_amount(U)
    wdr36: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=binding * pwp2 * wdr36, per_cycle=[move(1, pwp2, pair), spend(1, wdr36)])
    split = cycle(rate=off * pair, per_cycle=[move(1, pair, pwp2), form(1, wdr36)])
    build = cycle(rate=binding * pair * module,
                  per_cycle=[move(1, pair, core), spend(1, module)], publish_extent=True)


pwp2, wdr36, pair, module = (
    cell.stock(nucleus, name, U) for name in ("free_pwp2", "free_wdr36", "pwp2_wdr36", "utp6_utp18")
)
parts: tuple[Component, ...] = (
    Pwp2Core(pwp2=pwp2, wdr36=wdr36, pair=pair, module=module, core=complement),
    Access(pool=pair).named("pwp2_wdr36_access"),
    *(rule for s, name in ((pwp2, "pwp2"), (wdr36, "wdr36")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional nuclear arrival for the TBL3 cohort."),
        degradation(s, 0.1 / T, source="Borrow TBL3 free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pwp2, wdr36, pair, module)}


# WDR36 (UniProt Q8NI36) supplies the nucleus pool read by Pwp2Core.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_wdr36 = expression_sources.replace_supply(
    parts, "WDR36", wdr36, route="nuclear", existing_message=True,
)
parts = expression_birth_wdr36.parts
start.update(expression_birth_wdr36.start)


# Human PWP2 (UniProtKB Q15269, GO:0005730 nucleolus, IDA) supplies Pwp2Core.
# Nucleolar PWP2 participates in the UTP-B module of the small ribosomal subunit processome.
# Consider free PWP2 before module assembly. Membership does not specify a unique order of
# binding. PMCID PMC4288182, PMID 34516797.
# Supply free PWP2 before WDR36 capture. The original binding order remains illustrative.
# Combine entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000241945, 0.2 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 919/400 T from the UniProt chain length. Select PWP2 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "PWP2", pwp2, location="nucleus", route="entry",
    resident=True, residues=919, ncpm=0.2, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
