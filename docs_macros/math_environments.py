"""Number mathematical statements and resolve page-local references during Markdown conversion."""

import re
from xml.etree.ElementTree import Element

from markdown import Markdown
from markdown.extensions import Extension
from markdown.inlinepatterns import InlineProcessor
from markdown.treeprocessors import Treeprocessor
from mkdocs.exceptions import PluginError

_PREFIXES = {
    "definition": "def",
    "proposition": "prop",
    "theorem": "thm",
    "lemma": "lem",
    "corollary": "cor",
}
_LABEL = r"(?:" + "|".join(_PREFIXES.values()) + r")-[a-zA-Z0-9][a-zA-Z0-9_-]*"
_TITLE_LABEL = re.compile(r"(?:^|\s+)#(\S*)\s*$")


class _Reference(InlineProcessor):
    """Mark references for resolution once all statements have numbers."""

    ANCESTOR_EXCLUDES = ("a", "code", "pre", "script")

    def handleMatch(self, m: re.Match[str], data: str) -> tuple[Element, int, int]:
        return Element("math-ref", target=m[1]), m.start(), m.end()


class _Statements(Treeprocessor):
    def run(self, root: Element) -> None:
        number = 0
        labels: dict[str, str] = {}
        for block in root.iter():
            classes = block.get("class", "").split()
            if not (block.tag == "details" or "admonition" in classes):
                continue
            kind = next((c for c in classes if c in _PREFIXES or c == "proof"), None)
            if kind is None or not len(block):
                continue
            if (
                block[0].tag != "summary"
                and "admonition-title" not in block[0].get("class", "").split()
            ):
                continue
            title = block[0]
            block.set("class", " ".join([*classes, "math-environment"]))
            if kind == "proof":
                continue
            number += 1
            name = f"{kind.capitalize()} {number}"
            # A formatted title can end with an inline element followed by the label.
            suffix = (title[-1].tail if len(title) else title.text) or ""
            match = _TITLE_LABEL.search(suffix)
            if match:
                label = match[1]
                if not re.fullmatch(_LABEL, label) or not label.startswith(
                    _PREFIXES[kind] + "-"
                ):
                    raise PluginError(
                        f"Expected a {_PREFIXES[kind]}- label for {name}, got {label}"
                    )
                if label in labels:
                    raise PluginError(f"Duplicate mathematical label {label}")
                labels[label] = name
                block.set("id", label)
                suffix = suffix[: match.start()]

            if len(title):
                title[-1].tail = suffix + ")"
                title.text = f"{name} (" + (title.text or "")
            elif suffix and suffix != kind.capitalize():
                title.text = f"{name} ({suffix})"
            else:
                title.text = name

        for ref in root.iter("math-ref"):
            label = ref.attrib.pop("target")
            if label not in labels:
                raise PluginError(f"Unknown mathematical reference [#{label}]")
            ref.tag = "a"
            ref.set("href", f"#{label}")
            ref.text = labels[label]


class _MathEnvironments(Extension):
    def extendMarkdown(self, md: Markdown) -> None:
        # Parse after code, links and Arithmatex. Number after inline processing,
        # before MkDocs collects anchors and validates links.
        md.inlinePatterns.register(
            _Reference(r"\[#(" + _LABEL + r")\]"), "math-ref", 75
        )
        md.treeprocessors.register(_Statements(md), "math-statements", 15)


def makeExtension() -> Extension:
    """Python-Markdown extension entry point."""
    return _MathEnvironments()
