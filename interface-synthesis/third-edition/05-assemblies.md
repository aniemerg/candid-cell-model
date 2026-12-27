# What can another process take?

*Third edition. [Second edition of this page](../second-edition/05-assemblies.md). The Python comes from [`examples/ch05_assemblies`](../../python-framework/examples/ch05_assemblies/).*

A component list says that a CAPZA1 variant cap contains two named proteins. Another list places that cap inside dynactin. A third contributor wants one intact cap for a different use. Which count should they read?

## Name the inventory once

The [dynactin card](../behavior/stage-a/cases/02.md) gives the nested descriptions from two records. In the teaching model each cap has a stable identity and a single holder. Its constituent views answer questions about where a protein is. They create no additional loose proteins.

```python
class Holder(Enum):
    FREE = "free"
    RESERVED = "reserved by a job"
    INCORPORATED = "incorporated in an assembly"
    OTHER_USE = "other use"


@dataclass(frozen=True)
class Protein:
    name: str  # one physical copy
    type: str  # its accession


@dataclass(frozen=True)
class Cap:
    name: str
    contains: tuple[Protein, ...]
    holder: Holder = Holder.FREE  # a single holder at any time
    intact: bool = True


@dataclass(frozen=True)
class Inventory:
    """Everything in one run. The modeler supplies how many of each exist."""

    caps: tuple[Cap, ...]
    loose: tuple[Protein, ...] = ()  # copies outside all caps and other holdings


def intact_available(inventory: Inventory) -> Known[int]:
    """Caps whose holder is free and whose parts remain intact."""
    return count(inventory.caps, where=lambda cap: cap.holder is Holder.FREE and cap.intact)


def loose(inventory: Inventory, type: str) -> Known[int]:
    """Individual copies of a type outside all intact caps and other holdings."""
    return count(inventory.loose, where=lambda protein: protein.type == type)


def total(inventory: Inventory, type: str) -> Known[int]:
    """Count each physical copy once, including contained copies."""
    contained = [protein for cap in inventory.caps for protein in cap.contains]
    return distinct(
        [*contained, *inventory.loose],
        by=lambda protein: protein.name,
        where=lambda protein: protein.type == type,
    )
```

The cap in this example is one such object.

```python
p1 = Protein("p1", "P47756")
p2 = Protein("p2", "P52907")
c1 = Cap("c1", contains=(p1, p2))  # the object in the chapter's block
```

A record listing a possible assembly supplies a type. A modeler supplies how many exist in this run. Supply one free cap, one cap already inside dynactin and one loose P47756. `total` then counts three P47756 copies, `loose` counts one and `intact_available` counts one cap. Keep a source’s unresolved multiplicity marker such as `(0)` in the evidence. Reading it as an observed stock of zero could make the assembly vanish.

## Publish the point at which access changes

Take the [held-cap history](../behavior/stage-a/work/D/02/draft-01.md). Both contributors need 1½ T before making one attempt. Neither reserves material during that interval. In this fiction assembly has priority on a tie. It takes a cap, holds it for one more T and incorporates it. An unsuccessful competing attempt expires.

| Time | One initial cap | Two initial caps |
| --- | --- | --- |
| 1 | c1 free | c1 and c2 free |
| 1½ | Assembly reserves c1. Other attempt fails. | Assembly reserves c1. Other use takes c2. |
| 2 | No free cap. Nothing incorporated. | No free cap. Nothing incorporated. |
| 2½ | c1 incorporated | c1 incorporated, c2 still held elsewhere |

The [immediate-incorporation reading](../behavior/stage-a/work/A/02/draft-01.md) gives the same free stock at 2 and a completed assembly at that time. The evidence does not choose. Let authors separate reserving, starting, completing, releasing and cancelling where the distinctions matter.

Now add an interruption at 2 in the held-cap history. Suppose cancellation returns the intact cap. The other user still gets nothing because its one attempt expired. If its author instead keeps an active request until 3, the release can enable a second claim at 2. The choice belongs to the requesting component. The framework must make the release visible at the agreed time.

## Assembly, access and action

Three further examples prevent an inventory from doing too much.

- [LIN7A scaffold](../parallel/rounds/R03/R03-D-120-CPX-7744/draft-01.md). A required interaction at formation can rule out a proposed start. Later loss of that interaction supplies no disassembly law. Specify maintenance separately.
- [Two receptor candidates](../parallel/rounds/R03/R03-A-123-P05305/draft-02.md). The same extracellular copy can be a candidate for two partners. Eligibility and access have to be checked for each partner. If both checks pass there are two possible pairings involving one copy. Concurrent binding remains a separate question.
- [Four gamma-containing pairs](../parallel/rounds/R03/R03-A-073-P59768/draft-01.md). Three are documented inside larger complexes. With complete membership coverage, one is outside. Under partial coverage the fourth might also be inside. Both histories can still have zero unpaired gamma copies.

## Publish what survives disassembly

If an action removes p1 from c1, say whether c1 ends, becomes a partial assembly or keeps a vacant position. Resolve the holder of p1, the fate of p2, and any reference to the old cap. An old observation that c1 contained both remains true of its date. A job waiting on an intact cap must revisit eligibility. If two authors disagree on whether the job can retain p2, surface the conflict at removal, before either spends p2 again.

## What Python forced here

- **A holder is one value.** `Holder` is an enumeration, so a cap cannot be free and reserved at once.
- **A copy is counted by its name.** A protein seen through the cap and through dynactin is one copy. `total` cannot count it twice.
- **Not translated: competing claims on one cap.** Reserving, incorporating, releasing and a losing attempt need a holder that two components may claim. In the chosen shape only a fact's owner sets it. [G18](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Populations and individuals](04-populations.md) · [Contents](README.md) · [Chemistry and change →](06-changes.md)
