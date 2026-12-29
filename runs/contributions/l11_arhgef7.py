"""At matched accessible RAC1-GDP and LC3-positive carriers vary
nephronectin contact. Follow Rac1 loading and Armus-dependent Rab7
reset. Include nucleotide-free Rac1 in both PIX and Rac totals. Use
existing Rac1 hydrolysis. Each exchange releases GDP and retains GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_itga8 import contact
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdhesionExchange(Component):
    source = (
        "Q14155 PMC2063707 beta-PIX localizes and activates Rac1 at "
        "adhesions. Project the adhesion signal to alpha8-beta1 contacts "
        "conditionally, assuming permissive GIT and rapid localization "
        "with half recruitment at one contact unit. No specific direct "
        "integrin interaction inferred. Borrow two-stage exchange from "
        "DENND2B at unit inputs. Assume persistent engagement during "
        "the nucleotide-free interval, already membrane-accessible Rac1."
    )
    adhesion: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    release = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=release * available * resting * adhesion / (adhesion + 1 * U),
        per_cycle=[move(1, resting, empty), spend(1, available), form(1, released)],
    )
    activate = cycle(rate=loading * empty * donor,
                     per_cycle=[move(1, empty, active), spend(1, donor), form(1, available)],
                     publish_extent=True)


gef = cell.stock(cytosol, "recruitable_beta_pix", U)
empty = cell.stock(cytosol, "beta_pix_nucleotide_free_rac1", U)
parts: tuple[Component, ...] = (
    AdhesionExchange(adhesion=contact, available=gef, resting=inactive, empty=empty,
                     active=rac, donor=gtp, released=gdp).named("arhgef7_adhesionexchange"),
    Access(pool=gef).named("beta_pix_access"),
    synthesis(gef, 0 * U / T, source="Optional focal adhesion PIX supply."),
    degradation(gef, 0.1 / T, source="Assume free lifetime of 10 T as for kalirin."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, empty: 0 * U}
