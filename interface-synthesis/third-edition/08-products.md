# Which message belongs to this polymerase?

*Third edition. [Second edition of this page](../second-edition/08-products.md). The Python comes from [`examples/ch08_products`](../../python-framework/examples/ch08_products/).*

Two polymerases are occupied. Two RNA molecules are bound. Two copies of a factor each make one contact of each kind. How many polymerases have a factor bound to **their own** product?

The [SCAF8 comparison](../parallel/rounds/R03/R03-B-104-Q9UPN6/draft-01.md) makes the bookkeeping visible. Separate records support RNA binding and binding to a feature of a polymerase. Whether the same copy does both on the same occasion is open. For a teaching test, supply complete contact lists and the following fictional pairings.

| Factor | Polymerase contacted | Its current product | RNA contacted in I | RNA contacted in II |
| --- | --- | --- | --- | --- |
| s1 | p1 | r1 | r1 | r2 |
| s2 | p2 | r2 | r2 | r1 |

In I both polymerases qualify. In II neither does. The number of factors with two contacts is two in both. The [independent survey reading](../parallel/rounds/R03/R03-C-104-Q9UPN6/draft-01.md) retains the uncertainty in the evidence about simultaneous binding. It would be a mistake to initialize the cell from the table without marking its assumptions.

## Describe the product while it is being made

```python
@dataclass(frozen=True)
class Locus:
    name: str
    chromosome_copy: str  # a copy on a particular chromosome


@dataclass(frozen=True)
class Job:
    """One polymerase working on one locus. A returning polymerase gets a new job."""

    name: str
    polymerase: str
    locus: Locus


@dataclass(frozen=True)
class RNA:
    name: str
    origin: Job  # may outlive the job and the chromosome copy
    stage: str  # current processing state


@dataclass(frozen=True)
class Contact:
    factor: str  # one copy of the factor
    partner: str  # the polymerase or RNA it touches


@dataclass(frozen=True)
class Snapshot:
    """What exists at one instant. The contact list is complete."""

    running: tuple[Job, ...]
    products: tuple[RNA, ...]
    contacts: tuple[Contact, ...]

    def current_product(self, polymerase: str) -> RNA | Nothing:
        """The product of this polymerase's running job. The relation ends when the job ends."""
        for rna in self.products:
            if rna.origin in self.running and rna.origin.polymerase == polymerase:
                return rna
        return nothing

    def touches(self, factor: str, partner: str) -> bool:
        return Contact(factor, partner) in self.contacts


def qualifying_polymerases(now: Snapshot) -> Known[int]:
    """Count distinct p with a common s contacting p and current_product(p)."""
    pairs: list[tuple[str, str]] = []
    for job in now.running:
        product = now.current_product(job.polymerase)
        if isinstance(product, Nothing):
            continue
        for factor in {c.factor for c in now.contacts}:
            if now.touches(factor, job.polymerase) and now.touches(factor, product.name):
                pairs.append((job.polymerase, factor))
    return distinct(pairs, by=lambda pair: pair[0])
```

The current relation ends when the job ends. The origin may outlive both the job and the chromosome copy.

Supply the two fictional pairings from the table.

```python
L = Locus("L", chromosome_copy="one particular chromosome")
J1 = Job("J1", polymerase="p1", locus=L)
J2 = Job("J2", polymerase="p2", locus=L)
r1 = RNA("r1", origin=J1, stage="nascent")
r2 = RNA("r2", origin=J2, stage="nascent")

on_polymerases = (Contact("s1", "p1"), Contact("s2", "p2"))

pairing_I = Snapshot(
    running=(J1, J2),
    products=(r1, r2),
    contacts=(*on_polymerases, Contact("s1", "r1"), Contact("s2", "r2")),
)

pairing_II = Snapshot(
    running=(J1, J2),
    products=(r1, r2),
    contacts=(*on_polymerases, Contact("s1", "r2"), Contact("s2", "r1")),
)

# The job J1 has ended. Its product keeps its origin. It is no longer p1's current product.
after_J1 = Snapshot(running=(J2,), products=(r1, r2), contacts=pairing_I.contacts)
```

`qualifying_polymerases` returns 2 for pairing I and 0 for pairing II. The number of factors with two contacts is 2 in both. After J1 ends, r1 still names J1 as its origin and p1 has no current product. If a new polymerase returns to the same locus it receives a new job. If a partly made product is transformed, say what survives of the old molecule and its connections. A release is a separate change from completion whenever another contributor can use the interval between them.

A run that represents only final transcript counts can answer a total product query. To let another author act on a nascent product, publish at least the stage, the relevant exposed part and the current relation to the job. The full sequence is optional when the requested behavior depends only on those facts.

## Where does a regulatory effect land?

The [CIRBP pair](../parallel/rounds/R03/R03-B-114-Q14011/draft-01.md) and [its independent counterpart](../parallel/rounds/R03/R03-C-114-Q14011/draft-01.md) distinguish stabilization, translation-related effects, and the target sets to which those effects might apply. A shared publication cannot join those effects into a single causal history.

Try an editorial comparison. Two messages each produce one unit of an abstract output per time while present. Both would last one unit of time. A stabilizing influence grants r1 a second interval. A second influence completely suppresses production by one message throughout its lifetime.

- If the suppressed message is r1, total output is one, from r2.
- If it is r2, total output is two, from r1.

Both starts have two messages, one stabilized and one suppressed. The overlap of the target sets is an input to the calculation. If the evidence cannot settle that overlap, return both totals. This example tests the interface. It assigns no measured law to CIRBP.

## A supply for new work can be distinct from existing stock

The [RARS2 example](../parallel/rounds/R03/R03-D-106-Q5T160/draft-01.md) follows one carrier through a stipulated change of state. Without ATP a new charging completion fails its material requirement. An already charged carrier can still be present. A reader looking for eligible inventory asks about its current state. A process making another one must check its current inputs. Rechecking the production requirements every time someone reads the product could erase existing inventory.

The same distinction applies upstream. A [promoter coactivation example](../parallel/rounds/R03/R03-D-122-CPX-6802/draft-01.md) treats presence of a factor as a proposed requirement. Passing the check does not establish activation. A missing presence report leaves the check open. Give a subsequent writer the supported conditional result and the missing input, without assigning a default transcription rate.

## What Python forced here

- **Two relations, two places.** `origin` is a field of the RNA, because it persists. `current_product` is asked of a snapshot, because it holds only while the job runs.
- **No product is `nothing`.** A polymerase without a running job has a known absence, which the reader must handle before using the product.
- **Not translated.** Where a regulatory effect lands, and a supply for new work kept apart from existing stock. Neither has a notation block. [G15](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Functions and regulation](07-functions.md) · [Contents](README.md) · [Choices and histories →](09-histories.md)
