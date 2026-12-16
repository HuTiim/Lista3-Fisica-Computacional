import numpy as np
from scipy.integrate import solve_ivp


def scipy_solve(fun, y0, t_span, t_eval=None, metodo='DOP853'):
    '''
    Resolve uma EDO de primeira ordem usando scipy.integrate.solve_ivp.

    INPUT
        fun (callable): Funcao f(t, y).
        y0 (float ou array): Condicao inicial.
        t_span (tupla): Intervalo (tempo inicial, tempo final).
        t_eval (iterable): Instantes em que queremos guardar a solucao.
        metodo (str): Metodo usado pelo solve_ivp.

    OUTPUT
        solucao (OdeSolution): Resultado retornado pelo scipy.
    '''
    solucao = solve_ivp(fun, t_span, y0,
                        t_eval=t_eval, method=metodo)
    return solucao