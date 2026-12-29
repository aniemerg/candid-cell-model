"""Expose competition between NatC and UBR4-KCMF1 for nascent UBE2M.

Q5T4S7. PMID 37891180 supports recognition of unacetylated substrates
in human cells and UBE2M protection by NatC. Replace the l07_naa30
effective UBR loss once. Preserve the original rate parameter as the
reference commitment hazard. Assume all such loss uses this complex
and a precharged cytosolic package covering priming and extension.
Compare NEDD8 loading at fixed NatC and incoming E2. Track tagged,
occupied and processed precursors alongside mature UBE2M forms.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions import l07_naa30 as nat, l09_turnover as p
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Degradation, synthesis, degradation


loss, = (part for part in nat.parts
         if isinstance(part, Degradation) and part.protein.key == nat.nascent.key)


class UBR4Commitment(Component):
    source = (
        "Replace the implicit 0.5/T loss with explicit commitment "
        "calibrated to the same initial hazard at unit active ligase "
        "and donor. No conversion of hepatocyte hours to T."
    )
    retirement: Flow = reads_flow(U / T)
    precursor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    redirect = control(target=retirement, replace=retirement.baseline * 0)
    commit = cycle(
        rate=loss.rate * precursor * ligase * package / (1 * U * U),
        per_cycle=[spend(1, precursor), spend(1, package), form(1, tagged)],
        publish_extent=True,
    )


class LigaseAssembly(Component):
    source = (
        "Q9P0J7. Human SIFI cryo-EM PDB 9D9Z, doi:10.1038/s41586-025-09074-z. "
        "Borrow two KCMF1 per UBR4 dimer for this client. Count scaffold "
        "in paired UBR4-calmodulin units, with exchangeable E2 implicit "
        "in the donor package. Assume independent KCMF1 occupancy and "
        "rapid equilibration before stable assembly. Set half occupancy "
        "at 1 U and maximal assembly at 0.2/T to recover 0.05 U/T "
        "at unit inputs. Retire assembled subunits together."
    )
    scaffold: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    rate = parameter(0.2 / T, nonnegative=True)
    assemble = cycle(
        rate=rate * scaffold * subunit * subunit / ((half + subunit) * (half + subunit)),
        per_cycle=[spend(1, scaffold), spend(2, subunit), form(1, complete)],
    )


scaffold = cell.stock(cytosol, "ubr4_calmodulin_pair", U)
kcmf1 = cell.stock(cytosol, "available_kcmf1", U)
active = cell.stock(cytosol, "active_ubr4_kcmf1", U)
tagged = cell.stock(cytosol, "ubr4_tagged_ube2m", U)
occupied = cell.stock(cytosol, "proteasome_ube2m", U)
products = cell.stock(cytosol, "ube2m_peptide_equivalents", U)
tagging = UBR4Commitment(retirement=loss.degrade, precursor=nat.nascent, ligase=active,
                         package=donor, tagged=tagged)
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_ube2m")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_ube2m")
parts: tuple[Component, ...] = (
    tagging, delivery, processing,
    LigaseAssembly(scaffold=scaffold, subunit=kcmf1, complete=active),
    synthesis(scaffold, 0.1 * U / T, source="Balance assembly and loss at 1 U scaffold."),
    synthesis(kcmf1, 0.15 * U / T, source="Two copies per complex plus free loss at 1 U."),
    degradation(scaffold, 0.05 / T, source="Assume 20 T lifetime as for assembled ligase."),
    degradation(kcmf1, 0.05 / T, source="Assume 20 T lifetime as for assembled ligase."),
    p.Access(pool=scaffold).named("ubr4_scaffold_access"),
    p.Access(pool=kcmf1).named("kcmf1_access"),
    degradation(active, 0.05 / T, source="Borrow 20 T NatC lifetime."),
)
start: dict[Stock, Quantity] = {
    scaffold: 1 * U, kcmf1: 1 * U, active: 1 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U}
