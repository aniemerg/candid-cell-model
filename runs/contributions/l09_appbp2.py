"""Q92624. PMIDs 26138980 and 37844242 support CRL2-APPBP2
recognition of a truncated SELENOV product. Start after premature
termination and ribosome release. No full-length turnover inferred.
Compare KLHDC10 clearance and free ELOB/C as this client pulse
varies. Track all intermediates as one client and one ligase, with
one E2 retained only during each transfer. Keep three ubiquitins in
the committed package through disposal.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_klhdc10 import ElonginExchange, TailCapture, TailTagging, pair, charged, e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Borrow the KLHDC10 preallocated neddylated core convention and
# three-transfer proxy. UBE2D is a replaceable donor assumption.
precursor, active, client, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "appbp2_nedd8_cul2_rbx1_sets", "active_crl2_appbp2", "truncated_selenov",
        "tagged_truncated_selenov", "proteasome_truncated_selenov", "truncated_selenov_peptides",
    )
)
stages = tuple(cell.stock(cytosol, f"appbp2_selenov_ub_{i}", U) for i in range(4))
loading = tuple(cell.stock(cytosol, f"appbp2_selenov_ub_{i}_with_ube2d", U) for i in range(3))
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=precursor, complexed=active).named("assemble_appbp2"),
    Access(pool=active).named("appbp2_ligase_access"),
    Access(pool=precursor).named("appbp2_precursor_access"),
    TailCapture(client=client, ligase=active, bound=stages[0],
                finished=stages[-1], product=tagged).named("appbp2_capture"),
    *(TailTagging(occupied=stages[i], e2=e2, package=charged, complexed=loading[i],
                  tagged=stages[i + 1]).named(f"appbp2_transfer_{i + 1}") for i in range(3)),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_truncated_selenov"),
    Process(bound=busy, free=free, products=products).named("process_truncated_selenov"),
    synthesis(precursor, 0 * U / T, source="Optional APPBP2 precursor pulse."),
    degradation(precursor, 0.1 / T, source="Borrow free KLHDC10 set lifetime."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, active, client, tagged, busy, products, *stages, *loading)
}
