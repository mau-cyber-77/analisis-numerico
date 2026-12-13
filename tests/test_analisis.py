import pytest

from temas.metodos_raices import MetodosRaices
from temas.metodos_numericos import AnalisisNumerico
from menu import leer_funcion_edo, menu


def test_convert_expression_accepts_caret_notation():
    solver = MetodosRaices()
    expr = solver.convert_expression("x^2 - 2")
    assert str(expr) == "x**2 - 2"


def test_convert_expression_rejects_empty_input():
    solver = MetodosRaices()
    with pytest.raises(ValueError):
        solver.convert_expression("   ")


def test_read_float_retries_after_non_numeric_input(monkeypatch, capsys):
    solver = MetodosRaices()
    entradas = iter(["abc", "2.5"])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(entradas))

    assert solver.read_float("valor: ") == 2.5
    assert "Entrada inválida" in capsys.readouterr().out


def test_biseccion_converges_to_root(monkeypatch, capsys):
    solver = MetodosRaices()
    entradas = iter(["x^2 - 2", "1", "2", "0.001"])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(entradas))

    solver.biseccion()

    output = capsys.readouterr().out
    aproximacion = float(output.split("valor aprx: ")[1].splitlines()[0])
    assert abs(aproximacion - 2**0.5) <= 0.001


def test_runge_kutta_4_approximates_exponential():
    solver = AnalisisNumerico()

    resultado, filas = solver.runge_kutta_4(lambda x, y: y, 0, 1, 1, 0.1)

    assert abs(resultado - 2.718281828459045) < 3e-6
    assert len(filas) == 10
    assert filas[-1][8] == 1


def test_main_menu_lists_runge_kutta_before_starting(monkeypatch, capsys):
    monkeypatch.setattr("builtins.input", lambda prompt="": "15")

    menu()

    salida = capsys.readouterr().out
    assert "14. Runge-Kutta de 4to orden" in salida
    assert "15. Salir" in salida


def test_runge_kutta_rejects_tuple_expression(monkeypatch):
    monkeypatch.setattr("builtins.input", lambda prompt="": "x, y")

    with pytest.raises(ValueError, match="expresion escalar"):
        leer_funcion_edo()


def test_invalid_runge_kutta_expression_returns_to_menu(monkeypatch, capsys):
    entradas = iter(["14", "x, y", "15"])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(entradas))

    menu()

    salida = capsys.readouterr().out
    assert "Error: Ingrese una expresion escalar" in salida
    assert "Saliendo del programa." in salida
