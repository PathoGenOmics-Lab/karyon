"""Folds each track's options and notes on the pages that catalogue the tracks.

A page there holds up to nine tracks, and each has a table of every option it
takes and a few paragraphs on how it behaves. Read in full they made the page
forty screens long, and the thing most people come for, the picture and the
lines that draw it, was lost between two tables. So the options and the notes
are a click away, under a line that says how many there are. The Markdown keeps
its plain headings, and a browser that finds a word inside a fold opens it.
"""

import re

PART = re.compile(
    r'<h4 id="(?P<id>[^"]+)">(?P<name>Options|Notes)<a class="headerlink".*?</a></h4>'
    r"(?P<body>.*?)(?=<h[1-4][ >]|\Z)",
    re.S,
)


def fold(part):
    says = "Notes"
    if part["name"] == "Options":
        rows = part["body"].count("<tr>") - part["body"].count("<thead>")
        says = f"Options <span>{rows}</span>"
    return (
        f'<details class="k-more" id="{part["id"]}">'
        f'<summary>{says}</summary>{part["body"]}</details>\n'
    )


def on_page_content(html, page, **_):
    if not page.file.src_uri.startswith("tracks/"):
        return html
    return PART.sub(fold, html)
