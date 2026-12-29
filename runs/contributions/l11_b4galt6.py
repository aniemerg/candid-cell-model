"""Compare GBA2 hydrolysis and ST3GAL5 and B3GNT5 products with and
without FAPP2. Add occupied FAPP2, ER, lumenal acceptor and extended lipids
to the GLTP backbone balance. Each transfer to GlcCer returns one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_arf1 import active as arf1
from runs.contributions.l02_b4galt3 import laccer
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l08_gltp import golgi
from runs.contributions.l09_turnover import Access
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
        "capacity and 1 T onward transit. Q96JA3 RHEA:77259 PMID "
        "17687330 supports human FAPP2 transfer and ARF1 and PI4P "
        "recognition. As in OSBP assume permissive PI4P, transient "
        "ARF1 contact and half recruitment at 1 U ARF1. Model one "
        "lipid per carrier. Choose 1 T capture at 1 U ARF1 and lipid, "
        "1 T release at ER and two nominal demands per T for free "
        "carrier. Protect loaded carrier. Buffer manganese and protons."
    )
    carrier: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(carrier, capacity=ceiling * carrier, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=transfer * carrier * outer * arf / (arf + 1 * U),
                    per_cycle=[spend(1, carrier), move(1, outer, loaded)])
    return_er = cycle(rate=release * loaded, per_cycle=[move(1, loaded, er), form(1, carrier)],
                      publish_extent=True)
    enter = flow(source=er, target=inner, rate=transit * er)
    extend = cycle(rate=turnover * enzyme * inner / (inner + 3 * U) * donor / (donor + 0.5 * U),
                   per_cycle=[move(1, inner, product), move(1, donor, released)], publish_extent=True)


carrier = cell.stock(cytosol, "active_fapp2", U)
loaded = cell.stock(cytosol, "glccer_bound_fapp2", U)
er = cell.stock(cytosol, "er_luminal_glccer", U)
inner = golgi_stock("luminal_glccer")
enzyme = golgi_stock("active_b4galt6")
route = LacCerSupply(carrier=carrier, loaded=loaded, arf=arf1, outer=golgi, er=er, inner=inner, enzyme=enzyme,
                     donor=gal, released=udp, product=laccer)
parts: tuple[Component, ...] = (
    route,
    # The loaded carrier is now unloaded at two destinations: the ER
    # lumen above and the plasma-membrane cytosolic leaflet in
    # l08_plekha8_pm, the second route R-HSA-9845055 asserts. Declare the
    # one allocation policy here, with the stock; no import of that
    # module is added. The free carrier keeps its own share above.
    Access(pool=loaded).named("glccer_bound_fapp2_access"),
    *(synthesis(s, 0.05 * U / T, source="Assume unit active pool at steady supply.") for s in (carrier, enzyme)),
    *(degradation(s, 0.05 / T, source="Borrow 20 T Golgi lifetime.") for s in (carrier, enzyme)),
)
start: dict[Stock, Quantity] = {carrier: 1 * U, loaded: 0 * U, enzyme: 1 * U, er: 0 * U, inner: 0 * U}
