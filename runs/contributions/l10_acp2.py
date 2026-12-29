"""MAR08493. Compare DCK phosphorylation against CDA deamination
during a finite lysosomal 5'-dCMP pulse. Explicitly supplied isomer
only, independent of 3'-nucleotide formation. Each hydrolysis releases
one local Pi. One deoxycytidine is retained across both compartments
until salvage or deamination.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_ent3 import active as carrier, acid, lysosome
from runs.contributions.l10_dck import dc
from runs.contributions.l10_ada1 import da
from runs.contributions.l10_pnp_dg import dg
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LuminalDeoxynucleotides(Component):
    source = (
        "Human ACP2 PMID 3191910. PMC12684396 distinguishes lysosomal "
        "3'-nucleotide turnover. Treat GEM 5'-dNMP specificity as conditional. "
        "Assume buffered water and 1/T maximal cleavage in permissive "
        "acid. PMID 15701636 ENT3 broad transport. Assume dilute symmetric "
        "0.1/(U T) exchange as for uridine, with matched volumes."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    acidity: Stock = reads_amount(U)
    amp_d: Stock = reads_amount(U)
    adenine_d: Stock = reads_amount(U)
    cyt_da: Stock = reads_amount(U)
    gmp_d: Stock = reads_amount(U)
    local_dg: Stock = reads_amount(U)
    cyt_dg: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.1 / (U * T), nonnegative=True)
    _gate = 1.5 * acidity / (1 * U + acidity)
    # MAR08494. Assume 1 U ACP2 midpoints and the ENT3 2.02 U uridine
    # scale for both deoxynucleosides. Compare cytosolic ADA1 input at
    # matched dAMP with and without competing dCMP. One Pi per dAMP.
    _available = removal * enzyme * _gate / (1 + (ester + amp_d + gmp_d) / (1 * U))
    _bases = free + outside + adenine_d + cyt_da + local_dg + cyt_dg
    _passage = exchange * carrier * _gate / (1 + _bases / (2.02 * U))
    # MAR08495. Follow dGMP as deoxyguanosine to DCK versus PNP,
    # counting guanine and deoxyribose separately after phosphorolysis.
    hydrolyze_g = cycle(rate=_available * gmp_d,
                        per_cycle=[move(1, gmp_d, local_dg), form(1, phosphate)], publish_extent=True)
    export_g = flow(source=local_dg, target=cyt_dg, rate=_passage * local_dg, publish_total=True)
    reentry_g = flow(source=cyt_dg, target=local_dg, rate=_passage * cyt_dg)
    hydrolyze = cycle(rate=_available * ester,
                      per_cycle=[move(1, ester, free), form(1, phosphate)], publish_extent=True)
    hydrolyze_a = cycle(rate=_available * amp_d,
                        per_cycle=[move(1, amp_d, adenine_d), form(1, phosphate)], publish_extent=True)
    export = flow(source=free, target=outside, rate=_passage * free, publish_total=True)
    reentry = flow(source=outside, target=free, rate=_passage * outside)
    export_a = flow(source=adenine_d, target=cyt_da, rate=_passage * adenine_d, publish_total=True)
    reentry_a = flow(source=cyt_da, target=adenine_d, rate=_passage * cyt_da)


active, dcmp, local, pi = stocks = tuple(
    cell.stock(lysosome, name, U) for name in ("active_acp2", "dcmp_5_prime", "deoxycytidine", "phosphate")
)
damp = cell.stock(lysosome, "damp_5_prime", U)
local_da = cell.stock(lysosome, "deoxyadenosine", U)
dgmp = cell.stock(lysosome, "dgmp_5_prime", U)
local_dg = cell.stock(lysosome, "deoxyguanosine", U)
route = LuminalDeoxynucleotides(enzyme=active, ester=dcmp, free=local, outside=dc,
                             gmp_d=dgmp, local_dg=local_dg, cyt_dg=dg,
                             amp_d=damp, adenine_d=local_da, cyt_da=da,
                             phosphate=pi, carrier=carrier, acidity=acid)
parts: tuple[Component, ...] = (
    route, Access(pool=da).named("cytosolic_deoxyadenosine_access"),
    synthesis(active, 0 * U / T, source="Optional mature lysosomal ACP2 delivery."),
    degradation(active, 0.05 / T, source="Borrow ENT3 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stocks, damp, local_da, dgmp, local_dg)}
