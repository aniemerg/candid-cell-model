"""O43307. Collybistin either loads CDC42 or carries gephyrin to the membrane.

GO:0005085, PMID 10559246 (purified hPEM-2 and NIH3T3 expression):
exchange on Cdc42 and not on Rac or RhoA. PMID 10607391: collybistin
II binds gephyrin and moves it into submembrane aggregates. PMID
16616186 (Cdc42-collybistin II structure with biochemistry): gephyrin
negatively regulates the exchange activity.

The recruited partner is gephyrin, taken 1:1 from l01_gphn.active.
A collybistin holding gephyrin does no exchange, so gephyrin supply
sets how much open collybistin is left for the second step, GDP
release from the shared l11_fgd5 CDC42 pool and GTP loading. Free
CDC42-GTP then feeds Par capture, PAK, Arp2/3 recruitment and GAP
reset already present. Compare those, and molybdenum cofactor output,
across collybistin supply at fixed gephyrin and CDC42.

Limiting cases, both assumed: inhibition by gephyrin is complete, and
gephyrin in the cluster is outside the soluble pool that adenylates
molybdopterin. Whether clustered gephyrin still makes cofactor is
unknown, not zero. Supply only the open form, collybistin II without
the SH3 domain or an SH3-released conformer. No neuroligin, receptor
capture or phosphoinositide step. Count collybistin in free, held
and the nucleotide-free CDC42 complex, gephyrin in soluble and held.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_gphn import active as gephyrin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as loaded
from runs.contributions.l12_dock9 import NucleotideExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollybistinExchange(NucleotideExchange):
    source = (
        "PMID 10559246 Cdc42-specific exchange. Borrow the l12_dock9 "
        "scheme and rates: 2/(U T) capture with GDP release, a "
        "nucleotide-free complex holding one factor, 2/(U T) GTP "
        "loading that frees it, and its 3/T ceiling on draws from "
        "the free factor. No measured rate is transferred."
    )


class GephyrinRecruitment(Component):
    source = (
        "PMID 10607391 and 16616186. Assumed: one gephyrin per open "
        "collybistin, 1/(U T) capture and 2 T residence. The gephyrin "
        "lattice, trimers and receptor contacts are absorbed into "
        "this one reversible state."
    )
    carrier: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * carrier * scaffold,
                    per_cycle=[spend(1, carrier), spend(1, scaffold), form(1, held)],
                    publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, carrier), form(1, scaffold)])


free, empty, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "membrane_open_arhgef9", "arhgef9_nucleotide_free_cdc42", "submembrane_arhgef9_gephyrin"))
# The exchange class publishes the one policy for free collybistin.
# Gephyrin keeps its policy in l01_gphn.
parts: tuple[Component, ...] = (
    CollybistinExchange(enzyme=free, resting=resting, bound=empty, donor=gtp, released=gdp,
                        active=loaded).named("l08b_arhgef9_cdc42_exchange"),
    GephyrinRecruitment(carrier=free, scaffold=gephyrin, held=held).named(
        "l08b_arhgef9_gephyrin_recruitment"),
    # Release and glycine receptor docking (l02_glrb_gphn) both draw on the cluster.
    Access(pool=held).named("submembrane_arhgef9_gephyrin_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal open collybistin supply."),
    degradation(free, 0.1 / T, source="Borrow the FGD5 and DOCK9 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
