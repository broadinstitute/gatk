#!/usr/bin/env python3
"""Unit tests for the reflow-md helper.

reflow-md refuses to write when the whitespace-normalized token stream changes, which guards
against lost or reordered words but is blind to indentation, since indentation is whitespace.
Losing an indent is still a content change in Markdown: a list item's continuation paragraph
pulled to the margin ends the list, and a folded indented code block becomes prose. These
tests cover exactly the cases that check cannot.

The helper is deliberately extensionless -- see its docstring for why -- so it is loaded by
path rather than imported by name.
"""

import importlib.util
import pathlib
import unittest

_HELPER = pathlib.Path(__file__).resolve().parents[1] / 'reflow-md'
_spec = importlib.util.spec_from_loader(
    'reflow_md',
    importlib.machinery.SourceFileLoader('reflow_md', str(_HELPER)),
)
reflow = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(reflow)


def lines(*xs):
    return '\n'.join(xs)


class TestParagraphsAndListItems(unittest.TestCase):

    def test_paragraph_is_joined(self):
        self.assertEqual(
            reflow.transform(lines('One', 'two', 'three.')),
            'One two three.')

    def test_list_item_keeps_marker_and_indent(self):
        self.assertEqual(
            reflow.transform(lines('- outer', '  wrapped', '  - inner', '    wrapped')),
            lines('- outer wrapped', '  - inner wrapped'))

    def test_list_continuation_paragraph_keeps_its_indent(self):
        # At the margin this paragraph would end the list instead of continuing the item.
        self.assertEqual(
            reflow.transform(lines('1. item', '   wrapped', '', '   Continuation', '   paragraph.')),
            lines('1. item wrapped', '', '   Continuation paragraph.'))


class TestVerbatimBlocks(unittest.TestCase):

    def test_fenced_block_is_untouched(self):
        text = lines('```', '  a', 'b', '```')
        self.assertEqual(reflow.transform(text), text)

    def test_table_and_heading_are_untouched(self):
        text = lines('# Heading', '', '| a | b |', '|---|---|')
        self.assertEqual(reflow.transform(text), text)

    def test_top_level_indented_code_is_untouched(self):
        # The second line's alignment is meaningful, as in AGENTS.md's WDL examples.
        text = lines('Text:', '', '    Int? x = if defined(y) then y', '                else z')
        self.assertEqual(reflow.transform(text), text)

    def test_indented_code_inside_list_item_is_untouched(self):
        text = lines('- item', '', '      code in item', '          more')
        self.assertEqual(reflow.transform(text), text)

    def test_indent_inside_list_is_measured_from_the_item_content(self):
        # Four columns is code at the margin but only a continuation paragraph under "1. ".
        self.assertEqual(
            reflow.transform(lines('1. item', '', '    Continuation', '    paragraph.')),
            lines('1. item', '', '    Continuation paragraph.'))

    def test_list_context_ends_at_an_unindented_block(self):
        self.assertEqual(
            reflow.transform(lines('- item', '', 'Text:', '', '    code', '    more')),
            lines('- item', '', 'Text:', '', '    code', '    more'))


class TestIdempotence(unittest.TestCase):

    def test_second_run_is_a_no_op(self):
        text = lines('- item one', '  wrapped', '', '  Continuation', '  of the item.', '',
                     '      code', '', 'Plain', 'paragraph.')
        once = reflow.transform(text)
        self.assertEqual(reflow.transform(once), once)


if __name__ == '__main__':
    unittest.main()
