"""PP2A competition in a nuclear MYC pulse already phosphorylated at T58.

CPX-26536 physical association, 1:1:1 A/C/B56α. Human cell work
PMC1430332 supports B56α-dependent S62 dephosphorylation. PMC8797792
ALPHA peptide competition reports 9.8 nM for pT58/pS62 versus 1320 nM
for pT58. Borrow only the affinity ratio under dilute, rapid-equilibrium
binding and equal subsequent transfer. Hold the second degron permissive.
This isolated branch cannot predict the net cellular effect on MYC.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_kdm2a import core as scf, ScfAssembly
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots, Tagging
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Reset(Component):
    source = (
        "CPX-26536 GO:0004722. Assume 1 T S62 removal time at 1 U "
        "B56α holoenzyme. Track hydrolyzed phosphate explicitly."
    )
    holo: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=rate_constant * holo * dual,
                   per_cycle=[spend(1, dual), form(1, mono), form(1, phosphate)],
                   publish_extent=True)


class WeakRecognition(Component):
    source = "PMC8797792. Scale the shared 1 U/T unit-input tagging law by the peptide ratio."
    active: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter((9.8 / 1320) / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * active * mono * donor,
                per_cycle=[spend(1, mono), spend(1, donor), form(1, tagged)],
                publish_extent=True)


core = cell.stock(nucleus, "pp2a_ac_core", U)
b56 = cell.stock(nucleus, "free_b56alpha", U)
other = cell.stock(nucleus, "competing_pp2a_regulators", U)
holo = cell.stock(nucleus, "active_pp2a_b56alpha", U)
reserve = cell.stock(nucleus, "other_pp2a_complexes", U)
receptor = cell.stock(nucleus, "free_fbxw7", U)
ligase = cell.stock(nucleus, "active_scf_fbxw7", U)
dual = cell.stock(nucleus, "myc_pt58_ps62", U)
mono = cell.stock(nucleus, "myc_pt58", U)
phosphate = cell.stock(nucleus, "myc_released_phosphate", U)
tagged = cell.stock(nucleus, "tagged_myc", U)
busy = cell.stock(nucleus, "proteasome_myc", U)
products = cell.stock(nucleus, "myc_peptide_equivalents", U)
# Borrow the 1:1 reversible assembly equation and assumed exchange rates
# for PP2A A/C dimers plus regulatory subunits. Background regulators
# sequester cores without assigning their unmodeled client specificities.
reset = Reset(holo=holo, dual=dual, mono=mono, phosphate=phosphate)
weak = WeakRecognition(active=ligase, mono=mono, donor=nuclear_donor, tagged=tagged)
strong = Tagging(ligase=ligase, client=dual, donor=nuclear_donor, tagged=tagged).named("tag_dual_myc")
parts: tuple[Component, ...] = (
    reset, weak, strong,
    ScfAssembly(core=core, receptor=b56, active=holo).named("assemble_b56a"),
    ScfAssembly(core=core, receptor=other, active=reserve).named("assemble_other_pp2a"),
    ScfAssembly(core=scf, receptor=receptor, active=ligase).named("assemble_fbxw7"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_myc"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_myc"),
    *(Access(pool=s).named(name) for s, name in (
        (core, "pp2a_ac_access"), (dual, "dual_myc_access"), (ligase, "fbxw7_access"),
        (holo, "b56a_access"), (reserve, "other_pp2a_access"))),
    *(synthesis(s, 0.05 * U / T, source="Assume receptor supply as for SKP2.")
      for s in (b56, other, receptor)),
    synthesis(core, 0.1 * U / T, source="Match both regulator streams combined."),
    *(degradation(s, 0.1 / T, source="Assume 10 T assembled lifetime.")
      for s in (holo, reserve, ligase)),
)
# Compare competition at fixed MYC. Track intact dual + mono + tagged +
# busy and peptide equivalents independently of the released phosphate.
start: dict[Stock, Quantity] = {
    core: 0.5 * U, b56: 0.5 * U, other: 0.5 * U, holo: 0 * U, reserve: 0 * U,
    receptor: 0.5 * U, ligase: 0 * U, dual: 0.25 * U, mono: 0 * U, phosphate: 0 * U,
    tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
