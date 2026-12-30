"""Connect terminal human chains to existing partners and assembly pools.

A free chain carries either its original N-terminal mark or no mark. Each
encounter reserves one partner equivalent and one of these forms. Dissociation
restores both exact inputs. Both forms use identical coefficients. There is
no homotypic preference or inferred effect of the mark. Where transport is
needed, a free nuclear chain can return to its original cytosolic pool for
ordinary turnover. Movement is an effective exchange with no explicit energy
or carrier kinetics. Occupied material is protected while engaged.

For assembly, one initial support unit represents one finite matched set of
the complementary subunits specified by the calling contribution. It is an
accounting unit, without an assumed stable physical precomplex. Every stage
first reserves its inputs reversibly. Commitment then retains both inputs.
The resulting unit carries each incorporated chain once, without resolving
its mark further. Stable partial sets can accumulate in a short pulse when
the next member is limiting. An explicit final partner, where supplied, is
withdrawn from its own shared pool and excluded from the initial support set.
No complete particle can appear without all of the indicated inputs.

U is an illustrative amount and T an illustrative interval. Contact borrows
the 1/(U T) encounter and 1/T release scales in partner_binding. Delivery
uses the 1/T translation completion scale. Alternatives and relative support
sizes are assumptions, never measurements. Access uses the shared 2/T
proportional limit when two or more processes can withdraw the same pool.
"""
from cellmodel import T, U
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.expression_sources import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.partner_binding import Contact


def connect(key, clients, target, *, association, release, exchange=None,
            support=None, commit=None, last=None, share_partner=False):
    """Use one reversible contact, or grow a finite set for an existing consumer."""
    parts = []
    start = {}
    place = cytosol if exchange is None else nucleus
    prefix = "joint_" + key + "_"

    def new(label, amount=0 * U):
        stock = cell.stock(place, prefix + label, U)
        start[stock] = amount
        return stock

    def allocate(pool, label):
        parts.append(Access(pool=pool).named(prefix + label + "_access"))

    def transfer(origin, destination, speed, label):
        parts.append(Delivery(incoming=origin, ready=destination, speed=speed).named(prefix + label))

    stages = []
    for gene, client in clients:
        forms = []
        for mark, protein in (("plain", client.plain), ("acetyl", client.processed)):
            tag = gene.lower() + "_" + mark
            # The original free-chain loss stays with the acetylation client.
            allocate(protein, tag)
            if exchange is not None:
                inward, outward = exchange
                arrived = new(tag + "_nuclear")
                transfer(protein, arrived, inward, tag + "_entry")
                transfer(arrived, protein, outward, tag + "_return")
                allocate(arrived, tag + "_nuclear")
                protein = arrived
            forms.append((tag, protein))
        stages.append(forms)
    if last is not None:
        # Its owning contribution already allocates this shared stock.
        stages.append([("partner", last)])

    assembly = support is not None
    left = new("complement", support) if assembly else target
    if share_partner:
        allocate(left, "existing")
    for index, forms in enumerate(stages):
        if assembly:
            if len(forms) > 1:
                allocate(left, f"set_{index}")
            result = target if index == len(stages)-1 else new(f"set_{index + 1}")
        for label, right in forms:
            held = new(label + "_held")
            parts.append(Contact(
                incoming=right, existing=left, occupied=held,
                association=association, release=release,
            ).named(prefix + label + "_pair"))
            if assembly:
                # Release returns this exact chain until its commitment.
                allocate(held, label + "_held")
                transfer(held, result, commit, label + "_incorporate")
        if assembly:
            left = result
    return tuple(parts), start
