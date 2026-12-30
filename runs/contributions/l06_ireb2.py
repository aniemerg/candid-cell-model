"""Conditional mitotic cohort. Compare FZR1 activity at equal initial
cyclin B1 and IRP2. Follow ferritin shell assembly and iron allocation.
Count bound plus free cyclin before APC tagging, both IRP2 states and
one phosphate per modified protein.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_iron import parts as iron_parts
from runs.contributions.l09_fzr1 import cyclin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MitoticIronControl(Component):
    source = (
        "PMID 18574241 G2/M CDK1-cyclin B1 phosphorylates IRP2 Ser157. "
        "CDC14A reverses this during exit. Assume residual B represents "
        "B1, rapid activation on assembly and tagging after dissociation. "
        "Assume unit encounters, 2/T access and 1 T residence. Approximate "
        "fast IRE repression of effective mixed shell production at "
        "1 U half effect with 25% residual binding after phosphorylation."
    )
    cyclin: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    protector: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly: Flow = reads_flow(U / T)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cyclin, capacity=limit * cyclin, grant=proportional)
    enzymes = share(cdk, capacity=limit * cdk, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(0.25, within=(0, 1))
    form_pair = cycle(rate=binding * cyclin * cdk, per_cycle=[move(1, cdk, complexed), spend(1, cyclin)])
    split = cycle(rate=release * complexed, per_cycle=[move(1, complexed, cdk), form(1, cyclin)])
    mark = cycle(rate=activity * complexed * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=removal * eraser * marked, per_cycle=[move(1, marked, free), form(1, pi)])
    # PMID 23891004 human cells, CIAO2A stabilizes IRP2 without Fe-S
    # insertion. Model protection as temporary exclusion from FBXL5
    # and mitotic marking, retaining IRE competence. Direct competition
    # and equal RNA affinity are hypotheses. Use one CIAO2A per IRP2,
    # 1/(U T) capture and 1/T release like the cyclin pair. Conserved
    # optional CIAO2A cohort excludes CIAO1-associated protein.
    protect = cycle(rate=binding * protector * free,
                    per_cycle=[move(1, free, protected), spend(1, protector)])
    expose = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, free), form(1, protector)])
    regulate = control(target=assembly, replace=assembly.baseline * (1 * U) /
                       (1 * U + free + protected + relative * marked))


cdk, pair, cdc14a, free, marked = (
    cell.stock(cytosol, n, U) for n in (
        "mitotic_available_cdk1", "active_ccnb1_cdk1", "active_cdc14a", "ireb2", "ireb2_p157",
    )
)
protector = cell.stock(cytosol, "free_ciao2a", U)
protected = cell.stock(cytosol, "ciao2a_irp2", U)
parts: tuple[Component, ...] = (
    # Bora priming in l05_bora and matrix entry in l03_cdk1_complex_i
    # both draw on the active pair.
    Access(pool=pair).named("l06_active_ccnb1_cdk1_access"),
    MitoticIronControl(cyclin=cyclin, cdk=cdk, complexed=pair, eraser=cdc14a,
                       free=free, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c,
                       protector=protector, protected=protected, assembly=iron_parts[1].produce),
    *(part for enzyme in (cdk, cdc14a) for part in (
        synthesis(enzyme, 0 * U / T, source="Conditional mitotic enzyme cohort."),
        degradation(enzyme, 0.02 / T, source="Assume slow free loss over 50 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cdk, pair, cdc14a, free, marked, protector, protected)}

parts = (*parts, *shared_draws(protector))
