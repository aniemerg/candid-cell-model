"""R-HSA-5658430 (Reactome release 99, BlackBoxEvent). The event lists
the SPRED1 (Q7Z699) and SPRED2 (Q7Z698) dimers as both input and
output: neurofibromin is lost from the membrane scaffold and the
adaptor survives. PMID 12600938 (serum or growth-factor pulse,
cultured fibroblasts) measured neurofibromin falling within minutes
and returning later, PMID 23661552 assigns the tagging to CUL3-KBTBD7.

l09_nf1 exposes only mobile NF1 and already owns the tagged pool,
the proteasome slot and the peptide product. Add the SPRED-held
cohort here. A ligase-docked or tagged NF1 leaves the GAP-active
stock that NRAS and RRAS2 hydrolysis read, an assumed loss of
access with no measurement behind it. Escape from the ligase and
the existing SPRED detachment are the reuse routes that compete
with commitment. Extraction returns one adaptor per NF1, so a
scarce proteasome keeps SPRED sites blocked as well as NF1 alive.

No basal ligase is present. Supply the l09_kbtbd7 adaptor pulse to
switch this on. Compare NRAS-GTP reset, SHOC2 loading and SPRED
reloading from mobile NF1 at fixed ligase and varied free
proteasome capacity. Count NF1 in mobile, both SPRED-held, three
ligase-held, three tagged, proteasome and peptide stocks. Count each
SPRED in free, NF1-bound, ligase-held and tagged stocks. Ubiquitin
return from the proteasome stays unresolved, as in l09_turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_spred2 import active as spred2_nf1, adaptor as spred2
from runs.contributions.l05_spred1 import adaptor as spred1, held as spred1_nf1
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_kbtbd7 import active as ligase, donor
from runs.contributions.l09_nf1 import busy
from runs.contributions.l09_turnover import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldNeurofibrominCapture(Recognition):
    source = (
        "Assumed. Borrow the mobile NF1 values of l09_nf1: capture and "
        "transfer 1/(U T) each, escape 0.5/T. Whether SPRED binding "
        "changes ligase access is unmeasured, so use equal access. "
        "One SPRED-held NF1 per ligase and one charged chain package "
        "per commitment. The ligase returns at tagging."
    )


class ScaffoldExtraction(Component):
    source = (
        "R-HSA-5658430 input and output SPRED dimer. Lump unfolding, "
        "removal from the adaptor and proteasome entry in one step. "
        "Borrow the l09_erad delivery encounter, 0.5/(U T) per free "
        "slot. One NF1 occupies one slot and frees one adaptor site."
    )
    tagged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    extract = cycle(
        rate=encounter * tagged * available,
        per_cycle=[spend(1, tagged), spend(1, available), form(1, occupied), form(1, adaptor)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, complexed, adaptor in (
    ("spred2", spred2_nf1, spred2), ("spred1", spred1_nf1, spred1),
):
    docked = cell.stock(cytosol, "kbtbd7_crl3_" + label + "_nf1", U)
    tagged = cell.stock(cytosol, "tagged_" + label + "_nf1", U)
    parts += (
        ScaffoldNeurofibrominCapture(
            free=ligase, client=complexed, complexed=docked, donor=donor, tagged=tagged,
        ).named("l09_nf1_" + label + "_capture"),
        ScaffoldExtraction(
            tagged=tagged, available=free, occupied=busy, adaptor=adaptor,
        ).named("l09_nf1_" + label + "_extraction"),
    )
    start.update({docked: 0 * U, tagged: 0 * U})
