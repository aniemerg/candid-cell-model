"""Hold nucleotide-free ciliary ARL6 during exchange for cargo exit.

Q9BW83, PMID 25443296 supports binding of nucleotide-free ARL6
by IFT27 off IFT-B, protection against aggregation and BBSome exit.
Do not assign GDP release to IFT27. Start with GDP-bound ARL6 already
in the cilium. Assume intrinsic nucleotide loss and rapid access to
cytosolic guanine nucleotides. Keep the IFT25/27 heterodimer intact.
No use of this route for BBSome import.

Compare SSTR3 and GPR161 export at fixed ciliary ARL6 input with
different IFT25/27 pools. Include unavailable, nucleotide-free,
protected, loaded, both coats and returned basal GDP-ARL6 in total
ARL6. Count displaced GDP, fresh GTP and existing uncoating Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_arl6 import switch
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_cyclase import gtp, gdp
from runs.nuclear_inventory import cell


class Arl6Protection(Component):
    source = (
        "Assume 4 T mean GDP residence and 1 T mean loss of unprotected "
        "apo switch. Match unit partner binding rates to cargo loading, "
        "allow 3/T free access. Use GTP-rich limit without GDP rebinding. "
        "Both forms bind GTP equally. Bound switch releases carrier on "
        "GTP capture. Ignore IFT27 nucleotide turnover over the pulse."
    )
    initial: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    unavailable: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(apo, capacity=limit * apo, grant=proportional)
    release = parameter(0.25 / T, nonnegative=True)
    loss = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    displace = cycle(rate=release * initial, per_cycle=[move(1, initial, apo), form(1, gdp)])
    aggregate = flow(source=apo, target=unavailable, rate=loss * apo)
    hold = cycle(rate=capture * apo * carrier, per_cycle=[move(1, apo, protected), spend(1, carrier)])
    direct = cycle(rate=load * apo * gtp, per_cycle=[move(1, apo, loaded), spend(1, gtp)])
    rescue = cycle(rate=load * protected * gtp,
                   per_cycle=[move(1, protected, loaded), spend(1, gtp), form(1, carrier)],
                   publish_extent=True)


initial, apo, carrier, protected, unavailable = (
    cell.stock(cilium, name, U) for name in (
        "arl6_gdp", "nucleotide_free_arl6", "available_ift25_ift27",
        "ift25_ift27_apo_arl6", "unavailable_apo_arl6",
    )
)
parts: tuple[Component, ...] = (
    Arl6Protection(initial=initial, apo=apo, carrier=carrier, protected=protected,
                   unavailable=unavailable, loaded=switch, gtp=gtp, gdp=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (initial, apo, carrier, protected, unavailable)}
