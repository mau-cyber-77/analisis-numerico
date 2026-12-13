# Análisis numérico

El programa reúne los métodos de búsqueda de raíces y los métodos numéricos del
parcial 2 en un solo menú.

## Ejecución

Desde la carpeta del proyecto, crea y prepara el entorno virtual (solo la
primera vez):

```text
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

Inicia el programa con el mismo intérprete del entorno virtual:

```text
.\.venv\Scripts\python.exe main.py
```

Esto asegura que se utilice el Python donde está instalada la dependencia
`sympy`. `main.py` inicia el programa y `menu.py` contiene el menú interactivo.

## Temas

Los módulos con los ejercicios están en `temas/`:

- `metodos_raices.py`: bisección, punto fijo, falsa posición, Newton-Raphson y
  secante, organizados en la clase `MetodosRaices`.
- `metodos_numericos.py`: interpolación, mínimos cuadrados y sistemas lineales.
  Incluye Runge-Kutta de cuarto orden para EDOs `y' = f(x,y)`. La clase
  `AnalisisNumerico` usa `__init__`, `self` y métodos de instancia.
- `clases_objetos.py` y `herencia.py`: ejercicios de clases, creación de
  objetos, llamadas a métodos, herencia y `super()`.

Las pruebas automatizadas están en `tests/` y se ejecutan con
`python -m pytest`.