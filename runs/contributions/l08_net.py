"""P23975 RHEA:70923. Conditional sympathetic surface uptake.
For human NET use the packet noradrenaline Km 0.46 µM (PMID 2008212)
at assumed 1 µM/U in the extracellular space. Keep 0.58 µM (PMID
8125921) as a separate sensitivity value. No transfer of dopamine Km.

PMID 11958479 documents intraneuronal noradrenaline deamination in
human sympathetic ganglia. Assign to cytosol-facing MAOA here. Its
existing FAD recovery consumes oxygen and makes peroxide. Count the
side-chain nitrogen in ammonium and the carbon skeleton in the aldehyde.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_maoa import resting, reduced, ammonium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NoradrenalineRecovery(Component):
    source = (
        "Assume an inward gradient, equal 3 U half scales for Na and Cl "
        "and 1/T saturated uptake. Borrow serotonin reduction rate from "
        "MAOA with rapid imine hydrolysis and buffered water. No vesicle "
        "storage or subsequent aldehyde reduction in this comparison."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    fad: Stock = reads_amount(U)
    fadh2: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    km = parameter(0.46 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    _ions = no / (no + 3 * U) * co / (co + 3 * U)
    uptake = cycle(rate=maximum * carrier * _ions * external / (external + km),
                   per_cycle=[move(1, external, internal), move(1, no, ni), move(1, co, ci)],
                   publish_extent=True)
    oxidize = cycle(rate=reduction * fad * internal,
                    per_cycle=[move(1, fad, fadh2), move(1, internal, aldehyde), form(1, nitrogen)],
                    publish_extent=True)


carrier, external, internal, aldehyde = (
    cell.stock(cytosol, name, U) for name in
    ("surface_slc6a2", "outside_noradrenaline", "noradrenaline", "dihydroxyphenylglycolaldehyde")
)
route = NoradrenalineRecovery(carrier=carrier, external=external, internal=internal,
                              no=sodium_out, ni=sodium_in, co=chloride_out, ci=chloride_in,
                              fad=resting, fadh2=reduced, aldehyde=aldehyde, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No additional delivery during the optional surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow TauT surface residence of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, external, internal, aldehyde)}
