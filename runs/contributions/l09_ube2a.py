"""One H2B-K120 cohort in a productive transcription region.

R03 P49459 IDA 284620 and GO:0000785 ISS 284638. PMC3118980,
reconstituted human RAD6–BRE1 on chromatin, supports transcription-
coupled H2B-K120 monoubiquitination. Track RAD6A only, use productive
Pol II to gate assembly and return each recruited factor after transfer.
Count occupied intermediates in every corresponding partner balance.
ENY2-associated removal can return the site and ubiquitin for reuse.
K120 is distinct from the K34 site in l09_msl2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.accessibility import productive
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


# Reactome R-HSA-8852128. Keep a single nuclear loading path for
# all RAD6Charging users, including other E2 classes. UBA1 total
# includes adenylate and thioester. Each holds one ubiquitin, and
# the adenylate retains one AMP equivalent until thioester formation.
adenylate = cell.stock(nucleus, "uba1_ub_adenylate", U)
thioester = cell.stock(nucleus, "uba1_ub_thioester", U)


class NuclearActivation(Component):
    source = (
        "R-HSA-8852128, PMID 6277905 and PMID 8010951. Track the "
        "first activation cycle, omitting second adenylation before "
        "E2 transfer as in l09_uba1. Assume rapid nuclear access to "
        "Ub, ATP and nucleotide products. Split the original 1 T "
        "unit-input lag equally across adenylation, thiol capture "
        "and E2 handoff. Only free E1 can retire."
    )
    enzyme: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    activation = parameter(3 / (U * U * T), nonnegative=True)
    conversion = parameter(3 / T, nonnegative=True)
    adenylate_ub = cycle(rate=activation * enzyme * ub * atp,
                         per_cycle=[spend(1, enzyme), spend(1, ub), spend(1, atp),
                                    form(1, intermediate), form(1, ppi)], publish_extent=True)
    conjugate = cycle(rate=conversion * intermediate,
                      per_cycle=[spend(1, intermediate), form(1, loaded), form(1, amp)],
                      publish_extent=True)


class RAD6Charging(Component):
    source = (
        "PMID 17597759. UBA1 transfers one Ub to one E2, returning "
        "free E1. All nuclear E2s compete for a common thioester. "
        "Use 1/3 T handoff at unit free E2 before allocation."
    )
    e1: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loading = parameter(3 / (U * T), nonnegative=True)
    charge = cycle(
        rate=loading * donor * free,
        per_cycle=[spend(1, donor), spend(1, free), form(1, e1), form(1, charged)],
        publish_extent=True,
    )

    def __init__(self, *, e1: Stock, free: Stock, charged: Stock, ub: Stock,
                 atp: Stock, amp: Stock, ppi: Stock) -> None:
        # Existing E2 callers specify their activation pools. They must
        # match the shared upstream reaction now paying the ATP cost.
        required = (activation.enzyme, activation.ub, activation.atp, activation.amp, activation.ppi)
        if any(given.key != shared.key
               for given, shared in zip((e1, ub, atp, amp, ppi), required)):
            raise ValueError("Nuclear E2 loading requires the common UBA1 activation pools")
        super().__init__(e1=e1, free=free, charged=charged, donor=thioester)


class H2BTransfer(Component):
    source = (
        "Reactome R-HSA-8942099, PMID 19410543 and PMID 21329877. "
        "WAC targets RNF20:RNF40 to productive Pol II. Assume one PAF "
        "complex per WAC and rapid docking at available polymerases. "
        "Set half response at 1 U productive Pol II. Lump E2 and site "
        "capture into one step. Use unit encounter and release scales "
        "with the earlier 0.15/T transfer estimate for occupied complexes."
    )
    paf: Stock = reads_amount(U)
    wac: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(0.15 / T, nonnegative=True)
    recruit = cycle(
        rate=assembly * ligase * paf * wac * pol / (1 * U + pol),
        per_cycle=[spend(1, ligase), spend(1, paf), spend(1, wac), form(1, scaffold)],
    )
    detach = cycle(
        rate=release * scaffold,
        per_cycle=[spend(1, scaffold), form(1, ligase), form(1, paf), form(1, wac)],
    )
    dock = cycle(
        rate=capture * charged * scaffold * site,
        per_cycle=[spend(1, charged), spend(1, scaffold), spend(1, site), form(1, bound)],
        publish_extent=True,
    )
    write = cycle(
        rate=activity * bound,
        per_cycle=[spend(1, bound), form(1, marked), form(1, free), form(1, ligase),
                   form(1, paf), form(1, wac)],
        publish_extent=True,
    )


# Preassembled PAF and WAC cohorts stay intact over the short pulse.
paf = cell.stock(nucleus, "available_paf_complex", U)
wac = cell.stock(nucleus, "available_wac", U)
scaffold = cell.stock(nucleus, "paf_wac_rnf20_rnf40", U)
bound = cell.stock(nucleus, "paf_wac_rnf20_rnf40_rad6ub_h2b", U)
e1 = cell.stock(nucleus, "active_uba1", U)
free = cell.stock(nucleus, "free_ube2a", U)
charged = cell.stock(nucleus, "charged_ube2a", U)
ligase = cell.stock(nucleus, "active_rnf20_rnf40", U)
site = cell.stock(nucleus, "free_h2bk120", U)
marked = cell.stock(nucleus, "h2bk120ub", U)
activation = NuclearActivation(enzyme=e1, ub=ubiquitin, atp=atp_c, amp=amp, ppi=ppi,
                               intermediate=adenylate, loaded=thioester)
charging = RAD6Charging(e1=e1, free=free, ub=ubiquitin, atp=atp_c, charged=charged, amp=amp, ppi=ppi)
writer = H2BTransfer(paf=paf, wac=wac, scaffold=scaffold, bound=bound,
                     charged=charged, free=free, ligase=ligase, pol=productive, site=site, marked=marked)
parts: tuple[Component, ...] = (
    Access(pool=ligase).named("rnf20_access"), Access(pool=scaffold).named("paf_wac_access"),
    activation, Access(pool=e1, ceiling=4 / T).named("nuclear_uba1_access"),
    Access(pool=thioester, ceiling=3 / T).named("nuclear_uba1_thioester_access"),
    charging, writer, Access(pool=free).named("ube2a_access"),
    *(synthesis(s, 0.05 * U / T, source="Assume steady replacement at unit abundance.")
      for s in (e1, free, ligase)),
    *(degradation(s, 0.05 / T, source="Borrow MSL2 20 T lifetime. Loaded E2 protected.")
      for s in (e1, free, ligase)),
)
# Add a ubiquitin pulse to compare allocation to UBA6 versus UBA1.
start: dict[Stock, Quantity] = {
    adenylate: 0 * U, thioester: 0 * U,
    paf: 1 * U, wac: 1 * U, scaffold: 0 * U, bound: 0 * U,
    e1: 1 * U, free: 1 * U, charged: 0 * U, ligase: 1 * U, site: 1 * U, marked: 0 * U,
}
