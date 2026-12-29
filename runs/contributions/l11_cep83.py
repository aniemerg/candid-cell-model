"""Optional new distal appendages add to pre-existing basal IFT recruitment.

The basal CPLANE pulse represents already competent sites. Added sites
must acquire a membrane before enhancing IFT loading. Count one functional
appendage set, one CEP83 equivalent and one vesicle per added dock.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow, spend
from runs.contributions.l12_cplane import recruit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AppendageDocking(Component):
    source = (
        "Q9Y592 rows 781541-2 IMP. PMID 23348840, mammalian centriole "
        "docking requires CEP83 and precedes TTBK2 recruitment. Model "
        "an ordered membrane docking route with vesicles as an assumed "
        "source. Pool other appendage components and hold completed "
        "sites stable. Match l12_cplane one T encounters at unit inputs."
    )
    sites: Stock = reads_amount(U)
    cep83: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    vesicles: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    incorporate = cycle(
        rate=assembly * sites * cep83,
        per_cycle=[move(1, sites, assembled), spend(1, cep83)],
    )
    dock = cycle(
        rate=capture * assembled * vesicles,
        per_cycle=[move(1, assembled, docked), spend(1, vesicles)], publish_extent=True,
    )


class BasalLoading(Component):
    source = (
        "Hypothesis: newly docked membrane permits extra peripheral IFT-A "
        "recruitment at positioned CPLANE. One extra unit doubles the "
        "reference request. No direct CEP83–IFT interaction inferred."
    )
    docked: Stock = reads_amount(U)
    loading: Flow = reads_flow(U / T)
    gain = parameter(1 / U, nonnegative=True)
    promote = control(target=loading, replace=loading.baseline * (1 + gain * docked))


sites = cell.stock(cytosol, "empty_appendage_sites", U)
cep83 = cell.stock(cytosol, "available_cep83", U)
assembled = cell.stock(cytosol, "cep83_distal_appendages", U)
vesicles = cell.stock(cytosol, "preciliary_vesicles", U)
docked = cell.stock(cytosol, "appendage_docked_membrane", U)
assembly = AppendageDocking(
    sites=sites, cep83=cep83, assembled=assembled, vesicles=vesicles, docked=docked,
)
loading = BasalLoading(docked=docked, loading=recruit.load)
parts: tuple[Component, ...] = (assembly, loading)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, cep83, assembled, vesicles, docked)}
