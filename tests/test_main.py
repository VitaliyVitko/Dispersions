import pytest
from io import StringIO
from unittest.mock import patch

from main import print_hi


class TestPrintHi:
    """Tests for the top-level ``print_hi`` utility."""

    def test_prints_greeting_with_name(self, capsys):
        print_hi("World")
        captured = capsys.readouterr()
        assert captured.out.strip() == "Hi, World"

    def test_prints_greeting_with_different_name(self, capsys):
        print_hi("PyCharm")
        captured = capsys.readouterr()
        assert captured.out.strip() == "Hi, PyCharm"

    def test_returns_none(self):
        result = print_hi("test")
        assert result is None

    def test_empty_string_name(self, capsys):
        print_hi("")
        captured = capsys.readouterr()
        assert "Hi," in captured.out

    def test_name_with_spaces(self, capsys):
        print_hi("John Doe")
        captured = capsys.readouterr()
        assert captured.out.strip() == "Hi, John Doe"
