%% INDICADORES Y RANKINGS MODALES (Applied Sciences, Tablas 2 y 3)
% Ejecutar despues de estabilidad_lifting_particiones_modales.m.
% Usa la realizacion modal discreta ZOH ya validada: Am_IL,Bm_IL,Cm_IL,
% Dm_IL,bloques_IL,Ts_IL. No modifica Kd ni las particiones existentes.
% Los rankings indican prioridad para la PARTE RAPIDA, como en el paper.
% El termino directo global Dm_IL queda siempre en la parte rapida y no
% participa en los indicadores de los bloques estrictamente propios.
% Requiere Control System Toolbox (dlyap).

%% 1. Opciones
exportarTablas_RM = false; % true: escribir dos archivos CSV en pwd

assert(exist('Am_IL','var')==1 && exist('Bm_IL','var')==1 && ...
    exist('Cm_IL','var')==1 && exist('Dm_IL','var')==1 && ...
    exist('bloques_IL','var')==1 && exist('Ts_IL','var')==1, ...
    'Ejecutar primero estabilidad_lifting_particiones_modales.m.');
assert(size(Bm_IL,2)==1 && size(Cm_IL,1)==1, ...
    'Este script utiliza los indicadores SISO del manuscrito.');
assert(isreal(Am_IL) && isreal(Bm_IL) && isreal(Cm_IL), ...
    'Se requiere la realizacion modal real.');
nb_RM = numel(bloques_IL);
n_RM = size(Am_IL,1);
idx_RM = [bloques_IL.idx];
assert(isequal(sort(idx_RM(:)).',1:n_RM), ...
    'Los indices modales no forman una particion valida.');

%% 2. Calculo de los cuatro indicadores (Seccion 3 del manuscrito)
Modo_RM = (1:nb_RM).';
Orden_RM = zeros(nb_RM,1);
Polos_RM = cell(nb_RM,1);
modp_RM = zeros(nb_RM,1);
g_RM = zeros(nb_RM,1);
r_RM = zeros(nb_RM,1);
eta_RM = zeros(nb_RM,1);
errorLyap_RM = zeros(nb_RM,1);
errorHSV1_RM = nan(nb_RM,1);
Ablock_RM = zeros(size(Am_IL));

for i_RM = 1:nb_RM
    ii_RM = bloques_IL(i_RM).idx;
    Ai_RM = Am_IL(ii_RM,ii_RM);
    Bi_RM = Bm_IL(ii_RM,:);
    Ci_RM = Cm_IL(:,ii_RM);
    ni_RM = numel(ii_RM);
    Ablock_RM(ii_RM,ii_RM) = Ai_RM;
    assert(ismember(ni_RM,[1 2]),'Bloque S%d no es de orden 1 o 2.',i_RM);
    pi_RM = eig(Ai_RM);
    Orden_RM(i_RM) = ni_RM;
    modp_RM(i_RM) = max(abs(pi_RM));
    assert(modp_RM(i_RM)<1,'S%d no es estrictamente estable.',i_RM);
    if ni_RM==1
        Polos_RM{i_RM} = sprintf('%.12g',real(pi_RM));
    else
        [~,jp_RM] = max(imag(pi_RM));
        ppos_RM = pi_RM(jp_RM);
        assert(imag(ppos_RM)>0 && abs(pi_RM(3-jp_RM)-conj(ppos_RM))<1e-8, ...
            'S%d no contiene un par conjugado.',i_RM);
        Polos_RM{i_RM} = sprintf('%.12g +/- j%.12g',real(ppos_RM),imag(ppos_RM));
    end

    % (1) Velocidad modal: modp_RM (menor modulo = mayor prioridad).
    % (2) Ganancia estatica: abs(Ci*(I-Ai)^(-1)*Bi).
    % Resolver sistema lineal: no usar inv ni convertir a polinomios.
    g_RM(i_RM) = abs(Ci_RM*((eye(ni_RM)-Ai_RM)\Bi_RM));
    % (3) Primer parametro de Markov de la parte estrictamente propia.
    r_RM(i_RM) = abs(Ci_RM*Bi_RM);
    % (4) Mayor HSV del BLOQUE considerado aisladamente.
    Wc_RM = dlyap(Ai_RM,Bi_RM*Bi_RM.');
    Wo_RM = dlyap(Ai_RM.',Ci_RM.'*Ci_RM);
    Wc_RM = (Wc_RM+Wc_RM.')/2;
    Wo_RM = (Wo_RM+Wo_RM.')/2;
    ec_RM = norm(Ai_RM*Wc_RM*Ai_RM.'-Wc_RM+Bi_RM*Bi_RM.','fro') / ...
        max(realmin,norm(Ai_RM*Wc_RM*Ai_RM.','fro')+norm(Wc_RM,'fro')+norm(Bi_RM*Bi_RM.','fro'));
    eo_RM = norm(Ai_RM.'*Wo_RM*Ai_RM-Wo_RM+Ci_RM.'*Ci_RM,'fro') / ...
        max(realmin,norm(Ai_RM.'*Wo_RM*Ai_RM,'fro')+norm(Wo_RM,'fro')+norm(Ci_RM.'*Ci_RM,'fro'));
    errorLyap_RM(i_RM) = max(ec_RM,eo_RM);
    % Factores PSD (tambien validos para gramianos singulares).
    [Uc_RM,Lc_RM] = eig(Wc_RM); dc_RM = diag(Lc_RM);
    [Uo_RM,Lo_RM] = eig(Wo_RM); do_RM = diag(Lo_RM);
    assert(all(dc_RM >= -1e-10*max(realmin,max(abs(dc_RM)))) && ...
           all(do_RM >= -1e-10*max(realmin,max(abs(do_RM)))), ...
           'Gramiano no semidefinido positivo en S%d.',i_RM);
    Rc_RM = Uc_RM*diag(sqrt(max(dc_RM,0)));
    Ro_RM = Uo_RM*diag(sqrt(max(do_RM,0)));
    eta_RM(i_RM) = norm(Ro_RM.'*Rc_RM,2);
    % Comprobacion analitica independiente para bloques reales escalares.
    if ni_RM==1
        eta1_RM = abs(Ci_RM*Bi_RM)/((1-Ai_RM)*(1+Ai_RM));
        errorHSV1_RM(i_RM) = abs(eta_RM(i_RM)-eta1_RM)/max(realmin,abs(eta1_RM));
    end
end
assert(norm(Am_IL-Ablock_RM,'fro')/max(1,norm(Am_IL,'fro'))<1e-8, ...
    'La matriz modal no es diagonal por bloques.');
assert(all(isfinite([modp_RM;g_RM;r_RM;eta_RM])),'Indicador no finito.');
assert(max(errorLyap_RM)<1e-8,'Residuo de Lyapunov excesivo.');
assert(all(errorHSV1_RM(Orden_RM==1)<1e-7),'Falla comprobacion HSV escalar.');

%% 3. Tabla 2: indicadores, en la numeracion modal original
Bloque_RM = arrayfun(@(i) sprintf('S%d',i),Modo_RM,'UniformOutput',false);
tabla_modal_IL = table(Bloque_RM,Orden_RM,Polos_RM,modp_RM,g_RM,r_RM,eta_RM, ...
    'VariableNames',{'Modo','Orden','Polos','ModuloP','g_i','r_i','eta_i'});
format long g
fprintf('\n--- TABLA 2: indicadores modales (D excluido) ---\n');
disp(tabla_modal_IL)

%% 4. Tabla 3: rankings de mayor a menor PRIORIDAD RAPIDA
% Desempates exactos: menor indice S_i; para r_i=0, primero mayor |Ci*Ai*Bi|
% entre los bloques con r_i=0, tal como se indica en el manuscrito.
segundoMarkov_RM = zeros(nb_RM,1);
for i_RM=1:nb_RM
    ii_RM=bloques_IL(i_RM).idx;
    if r_RM(i_RM)==0
        segundoMarkov_RM(i_RM)=abs(Cm_IL(:,ii_RM)*Am_IL(ii_RM,ii_RM)*Bm_IL(ii_RM,:));
    end
end
[~,rankP_RM] = sortrows([modp_RM,Modo_RM],[1 2]);
[~,rankG_RM] = sortrows([-g_RM,Modo_RM],[1 2]);
[~,rankR_RM] = sortrows([-r_RM,-segundoMarkov_RM,Modo_RM],[1 2 3]);
[~,rankH_RM] = sortrows([-eta_RM,Modo_RM],[1 2]);
rankings_IL = struct('velocidad',rankP_RM(:).','ganancia',rankG_RM(:).', ...
    'acoplamiento',rankR_RM(:).','hankel',rankH_RM(:).');
criterios_RM = {'Modulo de polos (asc.)'; 'Ganancia estatica (desc.)'; ...
    'Acoplamiento CB (desc.)'; 'HSV por bloque (desc.)'};
rankMat_RM = [rankP_RM(:).';rankG_RM(:).';rankR_RM(:).';rankH_RM(:).'];
rankText_RM = cell(4,1);
for i_RM=1:4
    rankText_RM{i_RM}=strtrim(sprintf('S%d ',rankMat_RM(i_RM,:)));
end
tabla_ranking_IL = table(criterios_RM,rankText_RM, ...
    'VariableNames',{'Criterio','PrioridadRapida'});
fprintf('\n--- TABLA 3: rankings (primero = mayor prioridad rapida) ---\n');
disp(tabla_ranking_IL)
fprintf('Max. residuo relativo Lyapunov = %.3e\n',max(errorLyap_RM));
if any(Orden_RM==1)
    fprintf('Max. error relativo HSV escalar = %.3e\n',max(errorHSV1_RM(Orden_RM==1)));
end
fprintf('D rapido (no incluido en indicadores) = %.12g\n',Dm_IL);

%% 5. Exportacion opcional (CSV conserva los valores numericos)
if exportarTablas_RM
    writetable(tabla_modal_IL,'tabla_2_indicadores_modales.csv');
    writetable(tabla_ranking_IL,'tabla_3_rankings_modales.csv');
    fprintf('Tablas CSV guardadas en %s\n',pwd);
end
% Las particiones no se modifican. Para el lifting posterior, seleccionar
% los bloques rapidos a partir de rankings_IL y definir el orden de las
% etapas lentas explicitamente. No confundir prioridad con fase temporal.
