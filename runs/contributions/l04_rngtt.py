"""Complete the upstream cap reaction for an A-first host RNA pulse.

O60942 RHEA:67004, human capping enzyme characterization PMID 9473487.
Represent the bifunctional full-length form only. First remove the
terminal phosphate of a nascent RNA. R-HSA-77081 and PMID 9512541
support a covalent enzyme-GMP intermediate. Release PPi on enzyme
charging. Transfer the retained GMP to RNA before dissociation. R-HSA-77077 links
capping enzyme, Pol II CTD, SPT5 and nascent RNA. Reserve one paused
Pol II as a DSIF-associated slot for each supplied eligible RNA, with
DNA and CTD phosphorylation implicit. Assume RNGTT remains occupied
through both reactions. Release back to the paused state for P-TEFb
or termination. The RNA tracks cap chemistry only, without crediting
an additional transcription completion. Rapid nucleotide exchange,
buffered water and metals. Count all bound stages in RNA, RNGTT and
Pol II inventories. Only unbound RNGTT turns over.

At equal triphosphate RNA and GTP input compare 0.1 and 1 U RNGTT.
Track diphosphate accumulation, substrate for RNMT and GTP available
to cyclase. Free plus bound RNA and guanylation extent
counts initial RNA. One Pi per triphosphatase event and PPi per charged enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rnmt import precursor
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_nak import phosphate_c
from runs import accessibility as pol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class CapPreparation(Component):
    source = (
        "O60942. Assume unsaturated encounters and 1/T hazard for each "
        "domain at unit partners like the subsequent RNMT step."
    )
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    held_cap: Stock = reads_amount(U)
    guanylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=recruitment * enzyme * paused * triphosphate,
        per_cycle=[spend(1, enzyme), spend(1, paused), move(1, triphosphate, initial)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=removal * initial,
        per_cycle=[move(1, initial, diphosphate), form(1, pi)], publish_extent=True,
    )
    charge = cycle(
        rate=transfer * diphosphate * donor,
        per_cycle=[move(1, diphosphate, charged), spend(1, donor), form(1, ppi)],
        publish_extent=True,
    )
    # One RNA end already held per charged enzyme. Assume a 1 T
    # intracomplex transfer delay independent of additional free GTP.
    discharge = parameter(1 / T, nonnegative=True)
    cap = cycle(
        rate=discharge * charged,
        per_cycle=[move(1, charged, held_cap)],
        publish_extent=True,
    )
    # R-HSA-77085, PMID 9512541. The GMP stays on the RNA. Only
    # after dissociation can RNMT or DXO encounter the cap. Assume
    # a 0.5 T release delay, shorter than unit-substrate transfer.
    dissociation = parameter(2 / T, nonnegative=True)
    release = cycle(
        rate=dissociation * held_cap,
        per_cycle=[move(1, held_cap, guanylated), form(1, enzyme), form(1, paused)],
        publish_extent=True,
    )


charged = cell.stock(nucleus, "rngtt_gmp_pol_ii_diphosphate_rna", U)
held_cap = cell.stock(nucleus, "rngtt_pol_ii_gpppa", U)
initial = cell.stock(nucleus, "rngtt_pol_ii_spt5_triphosphate_rna", U)
active = cell.stock(nucleus, "active_rngtt", U)
triphosphate = cell.stock(nucleus, "triphosphate_first_a_rna", U)
diphosphate = cell.stock(nucleus, "diphosphate_first_a_rna", U)
route = CapPreparation(enzyme=active, paused=pol.paused, initial=initial, triphosphate=triphosphate, diphosphate=diphosphate,
                       charged=charged, held_cap=held_cap, guanylated=precursor, donor=gtp, pi=phosphate_c, ppi=ppi)
# RNGTT (UniProt O60942, RHEA:67004) supplies the nucleus pool read by CapPreparation.
# Fold the cytosolic chain before nuclear entry. Assume one available site per mature chain,
# with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "RNGTT", active, 0.1 * U / T,
    source='Effective production and entry of active nuclear RNGTT.',
    route="nuclear_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("rngtt_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow RNMT 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {charged: 0 * U, held_cap: 0 * U, initial: 0 * U, active: 1 * U, triphosphate: 0 * U, diphosphate: 0 * U}
start.update(expression_birth.start)
