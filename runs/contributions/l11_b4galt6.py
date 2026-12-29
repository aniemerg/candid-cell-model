"""Compare GBA2 hydrolysis and ST3GAL5 and B3GNT5 products with and
without FAPP2. Add ER, lumenal acceptor and extended lipids once each
to the GLTP backbone balance. Each transfer to GlcCer returns one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_b4galt3 import laccer
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l08_gltp import golgi
from runs.contributions.l12_lactose import gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LacCerSupply(Component):
    source = (
        "Q9UBX8 RHEA:31495, PMID 24498430. PMID 3099851 human proximal "
        "tubular membrane preparation with detergent and divalent ions "
        "gave apparent Km 3 micromolar GlcCer and 0.5 micromolar UDP-Gal. "
        "Isoform contribution unresolved. Assume 1 U equals 1 micromolar "
        "accessible substrate equivalent and maximum turnover 1/T. "
        "PMID 17923531 motivates FAPP2 return via ER. Assume access to "
        "GLTP-supplied lipid, rapid ER scrambling and buffered vesicle "
        "capacity, with 1 T unit transfer and 1 T onward transit. "
        "Buffer manganese and protons."
    )
    carrier: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    return_er = flow(source=outer, target=er, rate=transfer * carrier * outer)
    enter = flow(source=er, target=inner, rate=transit * er)
    extend = cycle(rate=turnover * enzyme * inner / (inner + 3 * U) * donor / (donor + 0.5 * U),
                   per_cycle=[move(1, inner, product), move(1, donor, released)], publish_extent=True)


carrier = cell.stock(cytosol, "active_fapp2", U)
er = cell.stock(cytosol, "er_luminal_glccer", U)
inner = golgi_stock("luminal_glccer")
enzyme = golgi_stock("active_b4galt6")
route = LacCerSupply(carrier=carrier, outer=golgi, er=er, inner=inner, enzyme=enzyme,
                     donor=gal, released=udp, product=laccer)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.05 * U / T, source="Assume unit active pool at steady supply.") for s in (carrier, enzyme)),
    *(degradation(s, 0.05 / T, source="Borrow 20 T Golgi lifetime.") for s in (carrier, enzyme)),
)
start: dict[Stock, Quantity] = {carrier: 1 * U, enzyme: 1 * U, er: 0 * U, inner: 0 * U}
