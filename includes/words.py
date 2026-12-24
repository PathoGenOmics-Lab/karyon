"""Keeps each word of a command in one piece on the page.

A browser breaks a line after a hyphen, so `--with-tree` came out as `--with-`
at the end of one line and `tree` at the start of the next, and the one thing a
stylesheet can do about it, never break inside code, sent a long command past
the edge of its column. So every word of code that has a hyphen or a neighbour
is given an element of its own, which stays whole for as long as it fits, and
the line breaks at the spaces between them. The text itself is as written, so a
copied command is the command.
"""

import re

PRE = re.compile(r"(<pre\b.*?</pre>)", re.S)
BASH = re.compile(r'(<div class="language-bash[^"]*">.*?</pre>)', re.S)
SAID = re.compile(r'(<div class="language-text[^"]*)(">(?:(?!</pre>).)*?karyon: )', re.S)
CODE = re.compile(r"(<code[^>]*>)([^<]*)(</code>)")
TEXT = re.compile(r">([^<]+)<")


def whole(match):
    return f'<span class="k-w">{match.group()}</span>'


def inline(html):
    return CODE.sub(
        lambda code: code[1] + re.sub(r"\S+", whole, code[2]) + code[3], html
    )


def on_page_content(html, **_):
    # The figures, the tables and the prose, but not the inside of a block.
    html = "".join(
        part if part.startswith("<pre") else inline(part) for part in PRE.split(html)
    )
    # What karyon answers is one long line, and is read rather than copied.
    html = SAID.sub(r"\1 k-said\2", html)
    return BASH.sub(
        lambda block: TEXT.sub(
            lambda text: ">" + re.sub(r"\S*-\S+", whole, text[1]) + "<", block[1]
        ),
        html,
    )
