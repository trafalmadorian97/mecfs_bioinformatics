import pytest
from markdown import Markdown
from mkdocs.exceptions import PluginError


def _markdown() -> Markdown:
    return Markdown(
        extensions=[
            "admonition",
            "pymdownx.details",
            "pymdownx.arithmatex",
            "docs_macros.math_environments",
        ],
        extension_configs={"pymdownx.arithmatex": {"generic": True}},
    )


def test_numbering_and_references() -> None:
    md = _markdown()
    html = md.convert(
        """See [#prop-result].

!!! definition "A *square* #def-square"

    A number of the form $x^2$.

??? proof

    See [#def-square].

!!! proposition "#prop-result"

    Squares are nonnegative.

???+ proof

    Immediate.
"""
    )
    assert 'id="def-square"' in html
    assert "Definition 1 (A <em>square</em>)" in html
    assert '<a href="#def-square">Definition 1</a>' in html
    assert 'id="prop-result"' in html
    assert '<a href="#prop-result">Proposition 2</a>' in html
    assert "<summary>Proof</summary>" in html
    assert 'open="open"' in html
    assert "Theorem 1" in md.reset().convert("!!! theorem\n    Another page.")


def test_literal_references() -> None:
    html = _markdown().convert("`[#def-code]` $[#prop-math]$ [[#lem-link]](url)")
    assert "<code>[#def-code]</code>" in html
    assert "[#prop-math]" in html
    assert '<a href="url">[#lem-link]</a>' in html


@pytest.mark.parametrize(
    "source",
    [
        "[#cor-unknown]",
        '!!! theorem "#lem-wrong"\n    Body',
        '!!! lemma "#lem-x"\n    First\n\n!!! lemma "#lem-x"\n    Second',
    ],
)
def test_invalid_reference(source: str) -> None:
    with pytest.raises(PluginError):
        _markdown().convert(source)
