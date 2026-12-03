%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Programa 3 de la Tarea 2 del Curso de Teoría y Práctica de Elementos 
%   Finitos.
% Posgrado en Matemáticas-UNAM-CDMX.
% Profesor: Dr. Daniel Castañon Quiroz. 
%   e-mail: daniel.castanon@iimas.unam.mx
% Alumno: Lic. Mauro Rafael Félix Castañeda. 
%   e-mail: m.felix@ciencias.unam.mx
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Programa que calcula el interpolador de la función
%
%           v(x,y) = cos(4 * pi* x) * ( ( cos(4 * pi* y) )^2)
%
%   en el dominio (0,1)x(0,1) utilizando los elementos finitos de 
%   Crouzeix-Raviart de primer grado.
% Salida: 
%   Tabla de convergencia del error en las normas L2 y H1 para la familia
%   de mallas proporcionada en la página del curso. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Declaración de las funciones necesarias en el programa principal.
%clear;clc; 
v = @v_f; % Función a interpolar.
grad_v = @grad_v_f; % Gradiente de la función a interpolar.
function_L2_error = @function_L2_error_f; % Función a integrar para el 
                                          % error en la norma L2.
function_H1_error = @function_H1_error_f; % Función a integrar para el 
                                          % error en la norma H1.
L1_norm = @L1_norm_f; % Función que calcula el error entre la función a
                  % interpolar y su interpolador en alguna norma.
calcular_tabla = @calcular_tabla_f; % Función que calcula los diferentes
                                    % vectores necesarios para crear la
                                    % tabla de convergencia.
make_table = @make_table_f; % Función que crea la tabla de convergencia.

%% El algoritmo principal del programa.
% Los archivos de la familia de mallas proporcionada. 
msh_filenames = ["square_1.m" "square_2.m" "square_3.m"...
                 "square_4.m" "square_5.m" "square_6.m"]; 

% Se crean los vectores con la información requerida.
[n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, err_rate_H1] = ...
    calcular_tabla_f(msh_filenames, v, grad_v, function_L2_error, ...
    function_H1_error, L1_norm);

% Se crea la tabla.
make_table(n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, err_rate_H1)

% Fin del algoritmo.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Funciones usadas en el programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function v_x_y = v_f(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La función exacta del problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa la función.
% Salida:
%   v_x_y (float): El valor de la función en el punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); y = punto(2); % Las coordenadas.

    v_x_y = cos(4 * pi* x) * ( ( cos(4 * pi* y) )^2); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [grad_v_x_y] = grad_v_f(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   El gradiente de la función exacta del problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa 
%       el gradiente de la función.
% Salida:
%   grad_v_x_y (float): El valor del gradiente de la función en el punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); y = punto(2); % Las coordenadas.

    grad_v_x_y = (-4 * pi) * [...
        sin( 4 * pi * x ) * ( ( cos( 4 * pi * y ) )^2 ) ...
        cos( 4 * pi * x ) * sin( 8 * pi * y )];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function J_K = J_matriz(msh, K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la matriz de la transformación afín T_K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
% Salida:
%   J_K (Arreglo de 2x2 de floats): La matriz de la transformación afín.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se escoge enumerar las aristas del simplejo como viene en la
    % estructura mesh.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2); % Nodo 0.
    z_1 = msh.nodes(msh.elems_nodes_conn(K,2),1:2); % Nodo 1.
    z_2 = msh.nodes(msh.elems_nodes_conn(K,3),1:2); % Nodo 2.

    % Las columnas de la matriz.
    col_1 = z_1 - z_0;
    col_2 = z_2 - z_0;

    % Se define la matriz como la traspuesta de la matriz cuyos renglones
    % son las columnas que deseamos que tenga.
    J_K = [col_1; col_2]';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function punto_K = T_K_transf_f(msh, K, punto_ref)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la transformación afín T_K que va del simplejo de
%   referencia al simplejo K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
%   punto_ref (Arreglo de 1x2 de floats): Punto en el simplejo de
%       referencia.
% Salida:
%   punto_K (Arreglo de 1x2 de floats): El punto en el simplejo K.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz de la transformación.

    % El punto a donde se transforma el origen.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2);

    % Se realiza la transformación y se trasponen los vectores a
    % convenciencia.
    punto_K = (J_K * punto_ref' + z_0')';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function punto_ref = T_K_transf_inverse_f(msh, K, punto_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la inversa de la 
%   transformación afín T_K. Ahora se va del simplejo K al de referencia.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
%   punto_K (Arreglo de 1x2 de floats): Punto en el simplejo K.
% Salida:
%   punto_K (Arreglo de 1x2 de floats): El punto en el simplejo de 
%       referencia.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz de la transformación.

    % Punto que es la preimagen del origen.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2);

    % Se realiza la transformación inversa y se traspone a conveniencia.
    b = punto_K - z_0;
    punto_ref = (J_K \ b')';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function coord_baric_i = coord_baricentricas(punto_ref)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor de la i-ésima coordenada baricéntrica del
%   punto dado.
% Entrada: 
%   i (int): índice de la coordenada baricéntrica.
%   punto_ref (Arreglo de 1x2 de floats): Punto del que se quiere conocer 
%       la i-ésima coordenada baricéntrica.
% Salida:
%   coord_baric_i (Arreglo de 3x2 de floats): El valor de las 
%       coordenadas baricéntricas, acomodados por renglones.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto_ref(1); y = punto_ref(2); % Las coordenadas del punto.

    % Dependiendo del índice, i.e, del renglón, 
    % se calcula la coordenada baricéntrica.
    coord_baric_i = [1 - x - y; x; y];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function grad_coord_baric_i = grad_coord_baricentricas()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente de la función que da la 
%       i-ésima coordenada baricéntrica.
% Entrada: 
%   NONE (No se necesita entrada, pues el gradiente es constante.)
% Salida:
%   grad_coord_baric_i (Arreglo de 3x2 de ints): El valor del gradiente de 
%       la función que da las coordenadas baricéntricas, ordenados por 
%       renglones.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % El gradiente de las diferentes coordenadas baricéntricas.
    grad_coord_baric_i = [-1 -1; 1 0; 0 1];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function value_shape_function_K = shape_function_K(msh, K, punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor de las funciones de forma en el 
%   simplejo K, acorde a la definción de los Elementos Finitos 
%   de Crouzeix-Raviart de primer grado y la transformación Pullback.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   punto (Arreglo de 1x2 de floats): Punto en donde se evaluan las
%   funciones de forma.
% Salida:
%   value_shape_function_K_i (Arreglo de 3x1 de float): El valor de las
%       funciones de forma en formato de una matriz de 3x1. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se transforma el punto en el simplejo K al de referencia, acorde a
    % la transformación Pullback.
    punto_ref = T_K_transf_inverse_f(msh, K, punto);

    % Se aplica la definción de la función de forma de los Elementos
    % Finitos de Crouzeix-Raviart en el simplejo de referencia. Se guardan
    % de manera que el índice del renglón corresponde con el índice de la
    % función de forma.
    value_shape_function_K = 1 - 2*coord_baricentricas(punto_ref);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function grad_shape_function_K = grad_shape_function_K(msh, K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente de las funciones de 
%   forma en el simplejo K, acorde a la definción de los Elementos Finitos
%   de Crouzeix-Raviart de primer grado y la transformación Pullback.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
% Salida:
%   grad_shape_function_K_i (Arreglo de 3x2 de floats): El gradiente de las
%       funciones de forma en formato de una matriz de 3x2.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz Jacobiana.

    % Se calcula el gradiente de las coordenadas baricéntricas.
    grad_coord_baric_i = grad_coord_baricentricas();

    % Se aplica la regla de la cadena debido a la transformación Pullback.
    grad_shape_function_K = ( (-2) * grad_coord_baric_i ) / J_K;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function param = param_cara_i_K(msh, K, i, t)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la parametrización de la cara i del simplejo K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   i (int): índice de la cara que se está tratando.
%   t (float): Punto perteneciente al intervalo [0,1] en donde se calcula
%       la parametrización. 
% Salida:
%   param (Arreglo de 1x2 de floats): El valor de la parametrización.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % El índice de la cara es el mismo que el del nodo que está opuesto,
    % i.e., el que no está en la cara.
    if i == 1
        punto_ini = msh.nodes(msh.elems_nodes_conn(K,2),1:2);
        punto_fin = msh.nodes(msh.elems_nodes_conn(K,3),1:2);
    elseif i == 2
        punto_ini = msh.nodes(msh.elems_nodes_conn(K,3),1:2);
        punto_fin = msh.nodes(msh.elems_nodes_conn(K,1),1:2);
    else
        punto_ini = msh.nodes(msh.elems_nodes_conn(K,1),1:2);
        punto_fin = msh.nodes(msh.elems_nodes_conn(K,2),1:2);
    end

    % El valor de la parametrización.
    param = t * (punto_fin - punto_ini) + punto_ini;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function value_dof_i = dof_i_f(msh, K, i, f_x_y)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el grado de libertad i-ésimo de la función a
%   interpolar, acorde a la definción de los Elementos Finitos de
%   Crouzeix-Raviart de primer grado.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   i (int): índice del grado de libertad.
%   f_x_y (Función): Función a la que se le calcula el i-ésimo grado de 
%       libertad.
% Salida:
%   value_dof_i (Float): El valor del í-esimo grado de libertad de la 
%       función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % El grado de libertad está dado como una integral de línea, que usando
    % una parametrización adecuada, se lleva a una integral sobre el
    % intervalo [0,1]. La cuadratura escogida es la de orden siete con
    % cuatro puntos exhibida en la Tabla 8.1, en la página 359 del libro
    % "Theory and Practice of Finite Elements" de Ern y Guermond.

    m = 0.5; % El punto medio del intervalo.
    delta = 1; % La distancia entre los puntos extremos del intervalo.

    % Se inicializan en ceros los puntos de Gauss y los pesos de la 
    % cuadratura.
    gauss_p = zeros(4,1);
    omega = zeros(2,1);

    % Los puntos de Gauss y su peso correspondiente.
    gauss_p(1) = m + (0.5 * delta) * sqrt((15 + 2 * sqrt(30))/35);
    gauss_p(2) = m - (0.5 * delta) * sqrt((15 + 2 * sqrt(30))/35);
    omega(1) = (0.25 - sqrt(5/6)/12) * delta;

    gauss_p(3) = m + (0.5 * delta) * sqrt((15 - 2 * sqrt(30))/35);
    gauss_p(4) = m - (0.5 * delta) * sqrt((15 - 2 * sqrt(30))/35);
    omega(2) = (0.25 + sqrt(5/6)/12) * delta;

    % Se comienza la aproximación de la integral.
    value_dof_i = 0;
    for l = 1:4
        % Se calcula la parametrización de la cara en el punto de Gauss.
        punto = param_cara_i_K(msh, K, i, gauss_p(l));
        % Se realiza la cuadratura.
        if l <= 2
            value_dof_i = value_dof_i + ( omega(1) * f_x_y(punto) ) ;
        else
            value_dof_i = value_dof_i + ( omega(2) * f_x_y(punto) );
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function dofs = calcular_dofs_f(msh, f_x_y)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que guarda en un arreglo los grados de libertad en cada
%   simplejo dado por la malla.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   f_x_y (Función): Función a la que se le quieren calcular sus grados de 
%       libertad. 
% Salida:
%   dofs_K (Arreglo de floats): Arreglo que contiene los diferentes valores
%       de los grados de libertad, acomodados por simplejo y por índice.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    dofs = zeros(msh.nb_elems,3); % Se inicializa la matriz en ceros.
    % Se itera sobre cada simplejo y sobre cada nodo.
    for K = 1:msh.nb_elems
        for i = 1:3
            % Se calcula el i-ésimo grado de libertad del simplejo K.
            dofs(K,i) = dof_i_f(msh, K, i, f_x_y); 
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_interpol = v_interpol_f(msh, K, dofs_K, punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del interpolador dados la función a
%   interpolar y el punto en el que se evalúa.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad del 
%       simplejo.
%   punto (Arreglo de 1x2 de floats): Punto en el simplejo K en donde se
%       evalúa el interpolador.
% Salida:
%   val_interpol (Float): El valor del interpolador de la función en el
%       punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se hace el producto matricial de la matriz de 1x3 que contiene los
    % grados de libertad con la matriz de 3x1 con los valores de las
    % funciones de forma.
    val_interpol = dofs_K * shape_function_K(msh, K, punto); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_grad_interpol = grad_v_interpol_f(msh, K, dofs_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente del interpolador dados los 
%   grados de libertad de la función a interpolar.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
% Salida:
%   val_interpol (Arreglo de 1x2 de floats): El valor del gradiente del 
%       interpolador de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se hace la multiplicación matricial de la matriz de 1x3 que conteiene
    % los grados de libertad y la matriz de 3x2 que contiene los gradientes
    % de las funciones de forma.
    val_grad_interpol = dofs_K * grad_shape_function_K(msh, K);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function funct_L2 = function_L2_error_f(msh, K, f_x_y, dofs_K, punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra sobre el simplejo de referencia para sacar el
%   error en la norma L2 de la función dada y su interpolador.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f_x_y (Función): Función a interpolar.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
%   punto_gauss (Arreglo de 1x2 de floats): Punto de Gauss en el se evalua 
%       la función a integrar.
% Salida:
%   funct_L2 (Float): El valor de la función a integrar
%       en el simplejo de referencia en el punto de Gauss dado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Como se integra sobre el simplejo de referencia, se hace la
    % transofrmación de coordenadas.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % La función que se integra es la composición de la función error al
    % cuadrado y la transformación T_K.
    funct_L2 = (v_interpol_f(msh, K, dofs_K, punto_K) - f_x_y(punto_K) )^2;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function funct_H1 = function_H1_error_f(msh, K, grad_f_x_y, dofs_K, ...
    punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra sobre el simplejo de referencia para sacar el
%   error en la norma H1 de la función dada y su interpolador.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   grad_f_x_y (Función): Gradiente de la función a interpolar.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
%   punto_gauss (Arreglo de 1x2 de floats): Punto de Gauss en el que se 
%       evalúa la función a integrar.
% Salida:
%   funct_H1 (Float): El valor de la función a integrar
%       en el simplejo de referencia en el punto de Gauss dado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Como se integra sobre el simplejo de referencia, se hace la
    % transofrmación de coordenadas.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % La función que se integra es la composición de la suma de la 
    % función error al cuadrado y la norma al cuadrado del gradiente de 
    % la función error, y la transformación T_K.
    grad_dif = grad_v_interpol_f(msh, K, dofs_K) - grad_f_x_y(punto_K);
    funct_H1 = dot(grad_dif, grad_dif);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function integral = cuadratura_simplex_ref(msh, K, f, f_x_y, dofs_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que aproxima la integral en el simplejo de referencia de una
%   función dada. Acorde a la cuadratura de orden 3 con 7 puntos 
%   exhibida en la página 360 del libro "Theory and Practice of Finite 
%   Elements" de Ern y Guermond.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f (Función): Función a la que se le quiere aproximar su integral.
%   f_x_y (Función): Función a interpolar, o su gradiente.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
% Salida:
%   integral (Float): El valor aproximado de la integral de la función en
%   el simplejo de referencia.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Coordenadas baricéntricas ordenadas según su multiplicidad.
    coor_baric = [1/3 1/3 1/3; 0.5 0.5 0; 1 0 0];
    
    % Se incializan en cero los puntos de Gauss de la cuadratura y después
    % se llenan acorde a la multiplicidad.
    gauss_p = zeros(7,2); 
    % El de multiplicidad 1.
    gauss_p(1,:) = [coor_baric(1,2) coor_baric(1,3)]; 
    % De multiplicidad 3.
    % Los correspondientes a las coordenadas [0.5 0.5 0].
    gauss_p(2,:) = [coor_baric(2,2) coor_baric(2,3)];
    gauss_p(3,:) = [coor_baric(2,1) coor_baric(2,2)]; 
    gauss_p(4,:) = [coor_baric(2,3) coor_baric(2,1)];
    % Los correspondientes a las coordenadas [1 0 0].
    gauss_p(5,:) = [coor_baric(3,2) coor_baric(3,3)];
    gauss_p(6,:) = [coor_baric(3,1) coor_baric(3,2)];
    gauss_p(7,:) = [coor_baric(3,3) coor_baric(3,1)];
    
    s = 0.5; % El área del simplejo de referencia.
    omega =[9*s/20 2*s/15 s/20]; % Los pesos de las 3 variantes.

    integral = 0; % Se incializa en cero la integral.

    % Se suma sobre el número de puntos de Gauss.
    for l=1:7
        % Para el punto con multiplicidad 1.
        if l == 1 
            integral = integral + ( omega(1) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)) );

        % Los demás puntos se consideran según su ordenamiento.
        % Los correspondientes a las coordenadas [0.5 0.5 0].
        elseif l <= 4 
            integral = integral + ( omega(2) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)));

        % Los correspondientes a las coordenadas [1 0 0].
        else
            integral = integral + ( omega(3) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)));
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function norm = L1_norm_f(msh, f, f_x_y, dofs)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la integral sobre el dominio (0,1)x(0,1) de una 
%   función dada.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   f (Función): Función a la que se le quiere aproximar su integral.
%   f_x_y (Función): Función a interpolar, o su gradiente.
%   dofs_K (Arreglo de floats): Arreglo que tiene todos los grados de
%       libertad de la malla.
% Salida:
%   norm (Float): El valor aproximado de la norma L1 de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    norm = 0; % Se inicializa en cero la norma.
    
    % Se separa la integral sobre el dominio integrales sobre los 
    % simplejos y se aplica el teorema del cambio de variable. Como el 
    % Jacobiano es constante, se saca de la integral.
    for K =1:msh.nb_elems
        jacobiano = abs(det(J_matriz(msh, K))); % Se calcula el Jacobiano.

        % Se leen los grados de libertad del simplejo.
        dofs_K = dofs(K,:); 

        % Se realiza la suma.
        norm = norm + ( jacobiano *...
            cuadratura_simplex_ref(msh, K, f, f_x_y, dofs_K) ); 
    end
    norm = sqrt(norm); % Se finaliza sacando raíz cuadrada.
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, ...
    err_rate_H1] = calcular_tabla_f(msh_filenames, f_x_y, grad_f_x_y, ...
    function_L2_error, function_H1_error, L1_norm)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula los arreglos necesarios para realizar la tabla de
%   convergencia requerida del problema.
% Entrada: 
%   msh_filenames (Arreglo de cadenas): Arreglo con los nombres de las
%       diferentes refinaciones de simplejos hechas sobre el dominio con
%       Gmsh.
%   f_x_y (Función): Función a interpolar.
%   grad_f_x_y (Función): Gradiente de la función a interpolar.
%   function_L2_error (Función): Función que se integra para luego sacar la
%       norma en L2 del error deseado.
%   function_H1_error (Función): Función que se integra para luego sacar la
%       norma en H1 del error deseado.
%   L1_norm (Función): Función que calcula la norma en L1 de un mapeo dado.
% Salida:
%   n_refinaciones (Arreglo de ints): El número de refinaciones.
%   h_vec (Arreglo de floats): Vector con la h de cada refinación.
%   err_L2 (Arreglo de floats): Vector con el error en la norma L2.
%   err_rate_L2 (Arreglo de floats): Vector con las tasas de convergencia
%       en L2. 
%   err_H1 (Arreglo de floats): Vector con el error en la seminorma H1.
%   err_rate_H1 (Arreglo de floats): Vector con las tasas de convergencia
%       en H1.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se inicializan las estructuras de datos necesarias.
    n_refinaciones = length(msh_filenames);
    err_L2 = zeros(n_refinaciones,1);
    err_H1 = zeros(n_refinaciones,1);
    h_vec = zeros(n_refinaciones,1);

    % Se inicializan en unos las tasas de convergencia.
    err_rate_L2 = ones(n_refinaciones,1);
    err_rate_H1 = ones(n_refinaciones,1);

    % Se itera sobre el número de iteraciones.
    for i = 1:n_refinaciones
        % Se lee la estructura msh con la función proporcionada.
        msh = read_mesh(msh_filenames(i));

        % Se calcula el h de la refinación con la función proporcionada.
        h_vec(i) = get_h_global(msh);

        % Se calculan los grados de libertad.
        dofs = calcular_dofs_f(msh, f_x_y);

        % Se calculan los errores.          
        err_L2(i) = L1_norm(msh, function_L2_error, f_x_y, dofs);
        err_H1(i) = L1_norm(msh, function_H1_error, grad_f_x_y, dofs);

        % Para las refinaciones consecuentes, se calculan las tasas.
        if i ~= 1 
            err_rate_L2(i) = log(err_L2(i) / err_L2(i-1)) / log(0.5);
            err_rate_H1(i) = log(err_H1(i) / err_H1(i-1)) / log(0.5);
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function make_table_f(n_refinaciones, h_vec, L2_error_vec, err_rate_L2, ...
    H1_error_vec, err_rate_H1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que crea la tabla y la muestra en la terminal para la
%   resolución del problema.
% Entrada:
%   n_refinaciones: (int): El número de refinaciones.
%   h_vec (Arreglo de floats): Vector con la h de cada refinación.
%   err_L2 (Arreglo de floats): Vector con el error en la norma L2.
%   err_rate_L2 (Arreglo de floats): Vector con las tasas de convergencia
%       en L2. 
%   err_H1 (Arreglo de floats): Vector con el error en la norma H1.
%   err_rate_H1 (Arreglo de floats): Vector con las tasas de convergencia
%       en H1.
% Salida:
%   NONE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % La numeración de las refinaciones.
    refinacion = linspace(1, n_refinaciones, n_refinaciones)';

    % Se crea la tabla.
    tabla = table(refinacion, h_vec,...
        L2_error_vec, err_rate_L2, H1_error_vec,...
        err_rate_H1, 'VariableNames', {'Refinación', ...
        'El h de la refinación',... 
        'Error en la norma L2', 'Tasa de convergencia en la norma L2',... 
        'Error en la seminorma H1',...
        'Tasa de convergencia en la seminorma H1'});

    % Se imprime la tabla en la terminal.
    disp(tabla) 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%