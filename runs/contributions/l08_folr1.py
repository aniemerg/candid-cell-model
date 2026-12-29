"""MAR05007. Follow oxidized folic acid competing with RFC.
PMID 19074442 human cell studies motivate FRα internalization
and PCFT-dependent escape from acidic endosomes. Assume fractional
release of tight-binding folic acid and one proton per free folate
transferred for accounting. No assertion of measured stoichiometry.

With an optional surface FRα pulse compare DHFR access and NHE6
use of shared recycling-endosome acid as PCFT delivery varies.
Track one folate per occupied receptor through to free lumenal
and cytosolic pools. Receptors return empty and only unoccupied
surface receptors turn over. Do not count vesicular trapping as
cytosolic availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_rfc import acid_out, folate
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nhe6 import protons, h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorFolate(Component):
    source = (
        "Borrow 0.4 nM surface binding scale from monkey kidney cells "
        "at 4 C (PMID 3461471), using RFC 1 µM/U. Approximate rapid "
        "binding and entry as one saturable process at 1/T. Assume "
        "tenfold slower acid-dependent release, 1 U lumenal midpoints "
        "and short net escape at 1/T, with return in 1 T."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(0.0004 * U, within=(0.000001, 1))
    internalize = parameter(1 / T, nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    recycle = parameter(1 / T, nonnegative=True)
    _acid = donor / (1 * U + donor)
    capture = cycle(rate=internalize * receptor * outside / (half + outside),
                    per_cycle=[move(1, receptor, cargo), spend(1, outside)], publish_extent=True)
    unbind = cycle(rate=release * cargo * _acid,
                   per_cycle=[move(1, cargo, returned), form(1, lumen)], publish_extent=True)
    recover = flow(source=returned, target=receptor, rate=recycle * returned)
    deliver = cycle(rate=escape * carrier * _acid * lumen / (1 * U + lumen),
                    per_cycle=[move(1, lumen, cyt), move(1, donor, spent)], publish_extent=True)


free, occupied, empty, pcft, local = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_folr1", "internal_folr1_folic_acid", "recycling_folr1",
    "recycling_endosome_slc46a1", "recycling_endosome_folic_acid",
))
parts: tuple[Component, ...] = (
    ReceptorFolate(receptor=free, cargo=occupied, returned=empty, carrier=pcft,
                   outside=acid_out, lumen=local, cyt=folate, donor=protons, spent=h_in),
    Access(pool=free).named("free_folr1_access"),
    Access(pool=acid_out).named("external_folic_acid_access"),
    *(part for stock in (free, pcft) for part in (
        synthesis(stock, 0 * U / T, source="Optional mature receptor and endosomal transporter."),
        degradation(stock, 0.1 / T, source="Borrow NHE6 residence of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
