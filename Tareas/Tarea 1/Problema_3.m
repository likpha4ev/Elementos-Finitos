%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Programa 3 de la Tarea 1 del Curso de Teoría y Práctica de 
%   Elementos Finitos.
% Posgrado en Matematicas-UNAM-CDMX.
% Profesor: Dr. Daniel Castañon Quiroz. 
%   e-mail: daniel.castanon@iimas.unam.mx
% Alumno: Lic. Mauro Rafael Félix Castañeda. 
%   e-mail: m.felix@ciencias.unam.mx
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Programa que calcula el interpolador de la función
%                   v(x) = cos(4 * pi * x)
%   en el intervalo (0,1) utilizando elementos finitos de Lagrange de
%   segundo grado.
%
% Salida: 
%   Tabla de convergencia del error en la norma L2 y la seminorma 
%   H1 para 10, 20, 40, 80 y 160 sub-intervalos en el mallado. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parámetros de entrada.
a=0; % Punto izquierdo del intervalo.
b=1; % Punto derecho del intervalo.
n_int_ini = 10; % Número inicial del total de sub-intervalos en el mallado.
n_ciclos = 5; % Número de ciclos de refinación pedido.

% Declaración de las funciones necesarias en el programa principal.
v = @v_exact; % La solución exacta del problema para comparar.
der_v = @vp_exact; % La derivada de la solución exacta del problema para
                   % comparar.
v_interpol = @v_interpol_f; % La función del interpolador.
der_v_interpol = @der_v_interpol_f; % La función de la derivada del 
                                    % interpolador.
cuadratura_error = @cuadratura_error_f; % Función de la cuadratura
                                        % Gaussiana para los errores en las
                                        % diferentes normas.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Inicio del algoritmo.
% Se inicializan en cero los arreglos necesarios para el ciclo principal
% del programa.
N_vec = zeros(1,n_ciclos); % Vector con el número de sub-intervalos en el 
                           % mallado.
L2_error_vec = zeros(1, n_ciclos); % Vector que contiene el error en L2 
                                   % para cada ciclo
H1_error_vec = zeros(1, n_ciclos); % Vector que contiene el error en H1 
                                   % para cada ciclo

% El refinamiento del mallado.
N_vec(1) = n_int_ini; %El primer ciclo no se refina
for k=2:n_ciclos
    % El siguiente ciclo contiene el doble de puntos que el anterior.
    N_vec(k) = 2 * N_vec(k-1); 
end
 
% El ciclo principal del programa.
for k=1:n_ciclos
    % Se declaran los parámetros relevantes de esta iteración.
    n_int = N_vec(k); % Número de sub-intervalos actual.
    n_nodos = 2 * n_int + 1; % El número de nodos entre [a,b].

    nodos = linspace(a, b, n_nodos); % Nodos de la malla.
    dofs = v(nodos);  % Grados de libertad del problema.

    % Arreglo que contiene los índices de los nodos del intervalo en el que
    % se está trabajando en la iteración, denominado el arreglo de
    % conectividad. Contiene los índices de los nodos que hay dentro de
    % un sub-intervalo dado (que en este caso son tres). Se inicializa en
    % cero.
    con = zeros(3,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Cálculo del error entre la función y su interpolador.
    % Se inicializan los errores en cero.
    error_L2 = 0; % El error en la norma L2.
    error_H1 = 0; % El error en la norma H1.

    % Por la linealidad de la integral, se calcula el error sobre cada
    % sub-intervalo.
    for i=1:n_int
        % Se llena el arreglo de conectividad para este sub-intervalo.
        con(1) = (2 * i) - 1;
        con(2) = con(1) + 1;
        con(3) = con(1) + 2;
        % El cálculo de los errores.
        error_L2 = error_L2 + cuadratura_error(nodos, dofs, v, ...
            v_interpol, con); 
        error_H1 = error_H1 + cuadratura_error(nodos, dofs, ...
            der_v, der_v_interpol, con); 
    end

    % Se guardan los valores de los errores en sus respectivos arreglos.
    L2_error_vec(k) = sqrt(error_L2);
    H1_error_vec(k) = sqrt(error_H1); 
end % Fin del ciclo principal.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Cálculo de la tasa de convergencia.
% Se inicializan en cero los arreglos con las tasas de convergencia de los
% errores en L2 y H1 respectivamente.
err_rate_L2 = zeros(1, n_ciclos); % Tasa de decrecimiento del error en L2.
err_rate_H1 = zeros(1, n_ciclos); % Tasa de decrecimiento del error en H1.

% La primer componente se le pone en uno pues no hay valores anteriores con
% los cuales comparar.
err_rate_L2(1) = 1.;
err_rate_H1(1) = 1.;

% Se calcula la tasa de convergencia para cada ciclo que se hizo del
% problema.
for i=2:n_ciclos
    err_rate_L2(i) = log(L2_error_vec(i) / L2_error_vec(i-1)) / log(0.5);
    err_rate_H1(i) = log(H1_error_vec(i) / H1_error_vec(i-1)) / log(0.5);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Creación de la tabla de convergencia.
cic = linspace(1, n_ciclos, n_ciclos); % Numeración por ciclo.
% Se crea la tabla.
tabla = table(cic',N_vec',L2_error_vec',err_rate_L2',H1_error_vec', ... 
    err_rate_H1','VariableNames',{'Ciclo', 'Número de sub-intervalos',... 
    'Error en la norma L2','Tasa de convergencia en la norma L2',... 
    'Error en la seminorma H1','Tasa de convergencia en la seminorma H1'});
% Se imprime la tabla en la terminal.
disp(tabla) 
% Fin del programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Funciones usadas en el programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = v_exact(x)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La función exacta del problema.
% Entrada: 
%   x (float o arreglo): Número en donde se evalúa la función.
% Salida:
%   val (float o arreglo): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    val = cos(4*pi*x); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = vp_exact(x)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Derivada de la solución exacta del problema.
% Entrada: 
%   x (float o arreglo): Número en donde se evalúa la función.
% Salida:
%   val (float o arreglo): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    val = (-1) * 4 * pi * sin(4*pi*x); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = v_interpol_f(x, nodos, dofs, con)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor del interpolador de la función v en el punto x,
%   considerando sólo el intervalo en el que se está en la iteración, dado
%   por la lista de conectividad.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   f (function): Función exacta del problema.
%   con (arreglo): El arreglo de conectividad entre los nodos y el
%       intervalo que se está considerando.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Los puntos extremos del intervalo en cuestión.
    x0 = nodos(con(1));
    x1 = nodos(con(3));
    
    eps = 1e-6; % Tolerancia para compensar errores numéricos.

    if( ( x + eps < x0 ) || ( x - eps > x1 ) )
       val = 0; % Si x está fuera del intervalo, la función vale cero.
    else
        xm = (x1 + x0) * 0.5; % Punto medio del intervalo.

        % Los grados de libertad en este intervalo.
        d0 = dofs(con(1));
        d1 = dofs(con(2));
        d2 = dofs(con(3));

        % La suma de las tres funciones base en el intervalo, con sus
        % respectivos grados de libertad.
        val = d0 * ( (x - xm) * (x - x1) / ( ( x0 - xm ) * ...
            ( x0 - x1 ) ) );
        val = val + d1 * ( (x - x0) * (x - x1) / ( ( xm - x0 ) * ...
            ( xm - x1 ) ) );
        val = val + d2 * ( (x - x0) * (x - xm) / ( ( x1 - x0 ) * ...
            ( x1 - xm ) ) );
    end  
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = der_v_interpol_f(x, nodos, dofs, con)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la derivada del interpolador de la función v en el punto
%   x, considerando sólo el intervalo en el que se está en la iteración, 
%   dado por la lista de conectividad.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   f (function): Función exacta del problema.
%   con (arreglo): El arreglo de conectividad entre los nodos y el
%       intervalo que se está considerando.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x0 = nodos(con(1));
    x1 = nodos(con(3));
    eps = 1e-6;
    if( ( x + eps < x0 ) || ( x - eps > x1 ) )
       val = 0;
    else
        xm = (x1 + x0) * 0.5;
        d0 = dofs(con(1));
        d1 = dofs(con(2));
        d2  = dofs(con(3));
        val = d0 * ( ( (x - xm) + (x - x1) ) / ( ( x0 - xm ) * ...
            ( x0 - x1 ) ) );
        val = val + d1 * ( ( (x - x0) + (x - x1) ) / ( ( xm - x0 )...
            * ( xm - x1 ) ) );
        val = val + d2 * ( ( (x - x0) + (x - xm) ) / ( ...
            ( x1 - x0 ) * ( x1 - xm ) ) );
    end 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = cuadratura_error_f(nodos, dofs, f, g, con)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Aproxima el valor de la integral, usando cuadratura Gaussiana, 
%   del error entre la función exacta, o su derivada, y el interpolador o
%   su derivada, dependiendo de la norma que se considere y del intervalo
%   en el que se encuentre.
% Entrada: 
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   f (function): La función exacta del problema o su dervidada.
%   g (function): La función del interpolador de la solución o su derivada.
%   k (function): La función exacta del problema.
%   con (arreglo): El arreglo de conectividad entre los nodos y el
%       intervalo que se está considerando.
% Salida:
%   val (float): El valor aproximado de la integral.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Los puntos extremos del intervalo.
    a = nodos(con(1));
    b = nodos(con(3));
    h = b - a; % La longitud del intervalo.

    % Puntos necesarios en la cuadratura Gaussiana.
    x2 = (b + a) * 0.5; % El punto medio del intervalo
    x1 = (-1.) * 0.5 * h * sqrt(3./5.) + x2;
    x3 = 0.5 * h * sqrt(3./5.) + x2;

    % Aproximación de la integral.
    val = 5. * (f(x1) - g(x1, nodos, dofs, con))^2;
    val = val + 8. * (f(x2) - g(x2, nodos, dofs, con))^2;
    val = val + 5. * (f(x3) - g(x3, nodos, dofs, con))^2;
    val = 0.5 * h * val;
    val = val / 9.;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%