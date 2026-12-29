"""R-HSA-77615, PMID 17369310. GABRA3 is a substrate for both ADAR
classes. Use only a supplied neuronal RNA cohort and its ADAR2 branch,
without extrapolating a tissue editing fraction. Assume a single eligible
adenosine per supplied RNA. Buffer water and protons, rapidly exchange
released ammonia with cytosol. Assume zinc and cofactors already bound.

R-HSA-77613. Human ADAR2 fragment structure (PMID 32597966)
supports an asymmetric homodimer. Interpret each active unit as
one assembled dimer and reserve one per bound message. Include bound
in both enzyme and RNA totals. Only free dimers dissociate. Assume
equal 0.5 T capture and processing times at unit availability.

Count both outcomes through common NXF1-NXT1 commitment, one receptor
pair per loaded message. Only the accessible edited subset is represented
here (see ENDOV, PMID 23912683). No RNA susceptibility is inferred for
the original unedited cohort. Compare equal incoming pulses with 0.1
and 1 U active ADAR2 for ENDOV fragment production at fixed ATP.
Count one downstream fragment per lost edited message including its
XRN1 clearance. Translation products remain generic, with no channel model.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_endov as nuclease, l04_nxf1 as tap
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Adar2Pair(Component):
    source = (
        "R-HSA-111238, PMID 16618704. Mammalian cell FRET supports " 
        "homodimers. Assume preassembly, 1 U dimer per T at 1 U monomer, " 
        "4 T residence as for TAP, 3/T joint access. Count two subunits " 
        "per free and engaged dimer. Compare equal total subunits supplied " 
        "as dimers or monomers for initial export of unedited RNA."
    )
    subunit: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(subunit, capacity=ceiling * subunit, grant=proportional)
    pair = cycle(rate=binding * subunit * subunit,
                 per_cycle=[spend(2, subunit), form(1, dimer)])
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, subunit)])


class HostDeamination(Component):
    source = "Assume 2/T joint access to RNA and ADAR2."
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(incoming, capacity=ceiling * incoming, grant=proportional)
    supply = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    engage = cycle(rate=association * enzyme * incoming,
                   per_cycle=[spend(1, incoming), spend(1, enzyme), form(1, bound)])
    convert = cycle(
        rate=activity * bound,
        per_cycle=[spend(1, bound), form(1, enzyme), form(1, edited), form(1, nitrogen)],
        publish_extent=True,
    )


class HostDelivery(Component):
    source = "Borrow 1 T capture at unit pair and 1 T combined export from TAP. Assume equal access."
    nuclear: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * nuclear * receptor,
                 per_cycle=[spend(1, nuclear), spend(1, receptor), form(1, loaded)])
    release = cycle(rate=transit * loaded,
                    per_cycle=[spend(1, loaded), form(1, message), form(1, receptor)])


monomer = cell.stock(nucleus, "adarb1_monomer", U)
active = cell.stock(nucleus, "active_adarb1", U)
bound = cell.stock(nucleus, "adar2_gabra3_bound", U)
incoming = cell.stock(nucleus, "gabra3_eligible", U)
edited = cell.stock(nucleus, "gabra3_inosine", U)
original_pair = cell.stock(nucleus, "tap_gabra3_original", U)
edited_pair = cell.stock(nucleus, "tap_gabra3_edited", U)
original = cell.stock(cytosol, "gabra3_original", U)
parts: tuple[Component, ...] = (
    HostDeamination(enzyme=active, bound=bound, incoming=incoming, edited=edited, nitrogen=ammonium),
    HostDelivery(nuclear=incoming, receptor=tap.pair, loaded=original_pair,
                 message=original).named("gabra3_original_delivery"),
    HostDelivery(nuclear=edited, receptor=tap.pair, loaded=edited_pair,
                 message=nuclease.message).named("gabra3_edited_delivery"),
    Adar2Pair(subunit=monomer, dimer=active),
    synthesis(monomer, 0 * U / T, source="Conditional neuronal pulse only."),
    degradation(monomer, 0.1 / T, source="Borrow 10 T ENDOV scale."),
)
start: dict[Stock, Quantity] = {
    monomer: 0 * U, active: 0 * U, bound: 0 * U, incoming: 0 * U, edited: 0 * U, original: 0 * U,
    original_pair: 0 * U, edited_pair: 0 * U,
}
