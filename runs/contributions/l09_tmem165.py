"""Golgi-directed pulse with a finite outward proton drive.

Q9HC07 RHEA:76631. PMID 32047108 measured heterologous human
TMEM165 transport. Use apparent calcium 21 µM and manganese 170 µM
with an assumed local 100 µM/U mapping for accessible ions only.
Assume alternative substrates compete at one site. Choose two H+
per divalent for illustrative electroneutral exchange because the
coefficient is unresolved. Model only initial net influx during an
outward proton drive. No voltage or pH calculation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l11_nckx5 import ca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DivalentLoading(Component):
    source = (
        "Use a shared saturated ceiling of 0.1 U/T per unit carrier "
        "at 2 U proton equivalents, comparable to l11_nckx5. Assume "
        "linear availability of exchangeable lumenal protons."
    )
    carrier: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    manganese: Stock = reads_amount(U)
    stored_ca: Stock = reads_amount(U)
    stored_mn: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    km_ca = parameter(0.21 * U)
    km_mn = parameter(1.7 * U)
    activity = parameter(0.05 / (U * T), nonnegative=True)
    capacity = activity * carrier * lumen / (1 + calcium / km_ca + manganese / km_mn)
    load_ca = cycle(rate=capacity * calcium / km_ca,
                    per_cycle=[move(1, calcium, stored_ca), move(2, lumen, cyt)],
                    publish_extent=True)
    load_mn = cycle(rate=capacity * manganese / km_mn,
                    per_cycle=[move(1, manganese, stored_mn), move(2, lumen, cyt)],
                    publish_extent=True)


# Follow NCKX5 Golgi boundary labels. Vary manganese and observe
# calcium left for the uniporter and the NCKX5 return reaction.
active = cell.stock(cytosol, "golgi_tmem165", U)
mn = cell.stock(cytosol, "manganese", U)
stored = cell.stock(cytosol, "golgi_manganese", U)
protons = cell.stock(cytosol, "golgi_exchangeable_protons", U)
route = DivalentLoading(carrier=active, calcium=calcium, manganese=mn,
                        stored_ca=ca, stored_mn=stored, lumen=protons, cyt=h_in)
parts: tuple[Component, ...] = (
    route, Access(pool=protons).named("golgi_proton_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced Golgi delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow NCKX5 illustrative lifetime."),
)
# Supply the proton pulse explicitly. Two protons leave per summed extent.
start: dict[Stock, Quantity] = {active: 1 * U, mn: 0 * U, stored: 0 * U, protons: 0 * U}
