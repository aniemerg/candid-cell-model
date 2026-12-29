"""O75665 to Q13099. OFD1-dependent distal appendages hold IFT88.

PMID 20230748 (Singla et al., Dev Cell 2010;18:410-424, mouse embryonic
stem cells and fibroblasts) is the record behind this signed edge, and
it names the intermediate step: Ofd1 localises to the distal ends of
centrioles, Ofd1-null centrioles are abnormally long, lack distal
appendages, fail to recruit IFT88 and do not form cilia. The positive
effect of OFD1 on IFT88 is therefore not a contact between the two
proteins; it runs through the distal appendage. A signed edge on its own
would fix neither that context nor a rate.

The cell already carries both halves. l12_c2cd3 licenses an immature
mother centriole with centriole-accessible OFD1 and then builds the
CEP83, SCLT1, FBF1, CEP164 and CEP89 set into the completed appendages
of l11_cep83, and l01_ift88 holds the free IFT88 that completes the
IFT-B1 complex. The step added here is the one between them: a completed
distal appendage recruits one IFT88 and lets it go again. With no
centriolar OFD1 there are no completed appendages and no recruitment, so
the Ofd1-null result is reproduced by the existing dependency rather
than by a switch of its own. The appendage is read, not consumed: it is
a structure that keeps recruiting, and l11_cep83 still spends it on
preciliary vesicle docking.

What changes for a downstream partner of IFT88. Recruited IFT88 is out
of available_ift88, the pool IFT-B1 completion draws on in l01_ift88, so
less IFT-B1 is finished and the kinesin departure and LRRC56 capture
that follow it fall, and the DZIP1 route of l01_dzip1_ift88 and the
RFX2 route of l07_rfx2 see the same pool.

Limited case to state plainly: this cell has no base-localised IFT-B1
species, so the recruited pool is the centriole-localised IFT88 the
paper scores and its only represented consequence is on free IFT88.
Whether base-localised IFT88 feeds B1 completion locally, which would
make recruitment productive rather than merely withholding, is
unresolved here and not zero. The appendage count, not centriole length,
carries the OFD1 dependence; centriole elongation, the other half of the
paper's phenotype, is not represented.

Measured in the source: the loss of distal appendages, of IFT88
recruitment and of cilia in Ofd1-null centrioles, and the distal
localisation of Ofd1. Not in it: any rate, affinity or copy number, and
no direct OFD1-IFT88 contact. Borrowed: 1/(U T) encounter at unit
inputs, the reference scale l11_cep83 and l12_c2cd3 use at this site.
Assumed: one IFT88 per appendage set and a 2 T residence.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ift88 import ift88
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cep83 import assembled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DistalRecruitment(Component):
    """A completed distal appendage holding one IFT88 at the centriole."""
    source = (
        "PMID 20230748, direction only. Borrow the 1/(U T) unit-input "
        "encounter of l11_cep83 and l12_c2cd3 at this site and assume a "
        "2 T residence. The appendage is read, not spent, so one set "
        "recruits repeatedly and remains available for preciliary "
        "vesicle docking in l11_cep83. No OFD1 term appears in the rate: "
        "the OFD1 requirement is already carried by the appendage, which "
        "l12_c2cd3 cannot complete without centriole-accessible OFD1."
    )
    appendages: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * appendages * free,
                    per_cycle=[move(1, free, recruited)], publish_extent=True)
    depart = cycle(rate=off * recruited, per_cycle=[move(1, recruited, free)])


recruited = cell.stock(cytosol, "distal_appendage_ift88", U)
parts: tuple[Component, ...] = (
    DistalRecruitment(appendages=assembled, free=ift88,
                      recruited=recruited).named("l12_ofd1_ift88_recruitment"),
    Access(pool=recruited).named("l12_distal_ift88_access"),
)
# available_ift88 keeps its one policy, free_ift88_access in l07_rfx2, and
# cep83_distal_appendages is only read here, so neither gains a policy.
# Compare completed IFT-B1, recruited IFT88 and kinesin departure across
# centriole-accessible OFD1 at fixed IFT88 and appendage components.
start: dict[Stock, Quantity] = {recruited: 0 * U}
