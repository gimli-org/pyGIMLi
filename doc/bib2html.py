"""Create the publication list for the documentation from a bib file."""

import json
import re
from pathlib import Path


def _entryToDict(entry):
    """Convert a bibtexparser 2 entry into a plain bibtex dictionary."""
    data = {"ID": entry.key, "ENTRYTYPE": entry.entry_type}
    for name, field in entry.fields_dict.items():
        data[name] = field.value
    return data


def _latexDecoderV2():
    r"""Build a LaTeX decoder for bibtexparser 2.x.

    Same as the one LatexDecodingMiddleware creates by default, but keeps
    stray ampersands intact. Some entries contain a plain (or even HTML
    escaped) "&" instead of "\\&", which pylatexenc would otherwise swallow
    as a tabular alignment character.
    """
    from pylatexenc.latex2text import (
        LatexNodes2Text,
        MacroTextSpec,
        SpecialsTextSpec,
        get_default_latex_context_db,
    )

    context = get_default_latex_context_db()
    context.add_context_category(
        "pygimli-bib-context",
        prepend=True,
        macros=[MacroTextSpec("url", simplify_repl="%s")],  # no '< ... >'
        specials=[SpecialsTextSpec("&", "&")],
    )

    return LatexNodes2Text(latex_context=context, math_mode="verbatim")


def _parseBibV1(fname):
    """Read a bibtex file with the bibtexparser 1.x API."""
    import bibtexparser
    from bibtexparser.bparser import BibTexParser
    from bibtexparser.customization import convert_to_unicode

    parser = BibTexParser()
    parser.customization = convert_to_unicode
    with Path(fname).open() as bibfile:
        library = bibtexparser.load(bibfile, parser=parser)

    return library.get_entry_list()


def _parseBibV2(fname):
    """Read a bibtex file with the bibtexparser 2.x API."""
    import bibtexparser
    from bibtexparser.middlewares import LatexDecodingMiddleware

    layers = [LatexDecodingMiddleware(decoder=_latexDecoderV2())]
    library = bibtexparser.parse_file(fname, append_middleware=layers)

    return [_entryToDict(entry) for entry in library.entries]


def parseBib(fname):
    """Read a bibtex file and return the entries sorted by year."""
    import bibtexparser

    if hasattr(bibtexparser, "parse_file"):  # bibtexparser 2.x
        references = _parseBibV2(fname)
    else:  # bibtexparser 1.x
        references = _parseBibV1(fname)

    references.sort(key=lambda x: x["year"], reverse=True)

    return references


def write_html(bibfile="gimliuses.bib"):
    """Return the publication list as JSON ready for the HTML template."""
    db = parseBib(bibfile)
    for entry in db:
        # "~" may already have been decoded into a non-breaking space
        entry["author"] = (
            entry["author"].replace("~", " ").replace("\u00a0", " ")
        )
        entry["author"] = re.sub(r"\s+and\s+", ", ", entry["author"])
        if "journal" not in entry:
            entry["journal"] = entry.pop("booktitle", "JOURNAL_MISSING")
        entry["journal"] = f"<i>{entry['journal']}</i>"
        if "doi" in entry:
            link = f"https://doi.org/{entry['doi']}"
            string = (
                f"<a target='_blank' href={link} data-toggle='tooltip' "
                f"title='Go to {link}'><i class='ai ai-doi ai-2x'></i></a>"
            )
        else:
            string = ""
        entry["doi"] = string

    return json.dumps(db, sort_keys=True, indent=4)
