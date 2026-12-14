%% PARETO - Applied Sciences. No ejecuta simulaciones ni modifica resultados previos.
% Ejecutar despues de prestaciones_incertidumbre, sensibilidad_lifting,
% margenes_estabilidad_lifting y coste_computacional_interlacing.
% Todos los objetivos se minimizan. Jmax, JErelMax, JUrelMax corresponden
% al escalon de 10 s, velocidades 4,10,20 m/s y todas las fases.
% Costes: multiplicaciones + sumas de la realizacion modal directa.
% RegNT: se incluye como referencia y candidato, sin inventar sus margenes.

figuras_PA = true;
exportar_PA = true;
incluirError_PA = false; % true: cuenta tambien e=r-y (RegNT solo cuando actualiza)
tol_PA = 1e-10; % tolerancia relativa para distinguir igualdad numerica

assert(exist('tablaCoste_CA','var')==1 && exist('tablaCosteRegNT_CA','var')==1, ...
    'Ejecute coste_computacional_interlacing primero.');
assert(exist('tablaPeor_PI','var')==1 && exist('tablaSensPeor_SL','var')==1 && ...
    exist('tablaMargenesPeor_ME','var')==1,'Faltan tablas de prestaciones/robustez.');
[tablaPareto_PA,frentes_PA,tablaResumenPareto_PA,validacion_PA] = pa_main( ...
    tablaCoste_CA,tablaCosteRegNT_CA,tablaPeor_PI,tablaSensPeor_SL, ...
    tablaMargenesPeor_ME,incluirError_PA,tol_PA);

disp('=== DATOS INTEGRADOS ===');
disp(tablaPareto_PA(:,{'ID','Criterio','N','CosteMedio','CostePico','Jmax','JErelMax','JUrelMax', ...
    'Pareto1Todos','Pareto2Todos','Pareto3Todos','Pareto1IL','Pareto2IL','Pareto3IL'}));
disp('=== FRENTES DE PARETO ==='); disp(tablaResumenPareto_PA);
for pa_i=1:numel(frentes_PA)
    fprintf('\n--- %s ---\n',frentes_PA(pa_i).Nombre);
    disp(frentes_PA(pa_i).Tabla(:,{'ID','Criterio','N','CosteMedio','CostePico','Jmax','JErelMax','JUrelMax', ...
        'MsMax','MtMax','GainUpperMin_dB','DelayMin_ms'}));
end
disp('=== VALIDACIONES ===');disp(validacion_PA);
if figuras_PA, pa_plot(tablaPareto_PA); end
if exportar_PA
    writetable(tablaPareto_PA,'pareto_datos_integrados.csv');
    writetable(tablaResumenPareto_PA,'pareto_resumen.csv');
    for pa_i=1:numel(frentes_PA)
        writetable(frentes_PA(pa_i).Tabla,sprintf('pareto_frente_%d.csv',pa_i));
    end
    save('pareto_interlacing_resultados.mat','tablaPareto_PA','frentes_PA', ...
        'tablaResumenPareto_PA','validacion_PA','incluirError_PA','tol_PA');
    % Copia de las tablas originales requeridas para rehacer el articulo.
    save('revision_applied_sciences_tablas.mat','tablaCoste_CA','tablaCosteRegNT_CA', ...
        'tablaPeor_PI','tablaSensPeor_SL','tablaMargenesPeor_ME','tablaPareto_PA','frentes_PA');
end
clear pa_i

%% Funciones locales
function [D,F,R,V]=pa_main(C,CNT,P,S,M,conError,tol)
C=[C;CNT];
assert(numel(unique(C.ID))==height(C),'IDs duplicados en coste.');
assert(numel(unique(P.ID))==height(P),'IDs duplicados en prestaciones.');
assert(numel(unique(S.ID))==height(S) && numel(unique(M.ID))==height(M),'IDs duplicados en robustez.');
assert(height(C)==height(P) && isequal(sort(C.ID),sort(P.ID)),'Conjuntos de IDs distintos.');
[ok,ip]=ismember(C.ID,P.ID); assert(all(ok)); P=P(ip,:);
assert(all(C.N==P.N) && all(strcmp(cellstr(C.Criterio),cellstr(P.Criterio))), ...
    'No coinciden criterio o N entre coste y prestaciones.');
assert(max(abs(C.nMedio-P.nMedio))<tol,'Orden medio no coincide.');
assert(all(P.Estable),'Existe una configuracion no estable en prestaciones.');
D=C; D.Criterio=cellstr(D.Criterio);
if conError, D.CosteMedio=D.OpsMediaConError; D.CostePico=D.OpsMaxConError;
else, D.CosteMedio=D.OpsMedia; D.CostePico=D.OpsMax; end
fields={'Jmax','JErelMax','JUrelMax','JmedioVelFases','VxPeorJ','FasePeorJ'};
for j=1:numel(fields), D.(fields{j})=P.(fields{j}); end
D.EstableTemporal=P.Estable;
D.Tipo=repmat({'Interlaced'},height(D),1);
D.Tipo(D.ID<0)={'RegNT'}; D.Tipo(D.ID==1)={'SR'};
sr=find(D.ID==1); assert(numel(sr)==1 && D.N(sr)==1);
il=D.ID>1; nt=D.ID<0; ref=D.ID>=1;
assert(nnz(il)==20 && nnz(nt)==5,'Se esperaban 20 IL y 5 RegNT.');
assert(isequal(sort(S.ID),sort(D.ID(ref))) && isequal(sort(M.ID),sort(D.ID(ref))), ...
    'IDs de robustez no coinciden con SR+IL.');
[~,is]=ismember(D.ID(ref),S.ID); [~,im]=ismember(D.ID(ref),M.ID);
assert(all(D.N(ref)==S.N(is)) && all(D.N(ref)==M.N(im)) && ...
    all(strcmp(D.Criterio(ref),cellstr(S.Criterio(is)))) && ...
    all(strcmp(D.Criterio(ref),cellstr(M.Criterio(im)))),'Criterios de robustez no coinciden.');
assert(all(S.Estable(is)) && all(M.EstableBase(im)),'Caso base inestable.');
fs={'MsMax','MtMax','MsrelMax','MtrelMax','VxMs','VxMt','rhoPhiMax'};
fm={'GainUpperMin','GainUpperMin_dB','DelayMin_ms','VxUpper','VxDelay','NumDelayFound'};
for j=1:numel(fs)
    a=nan(height(D),1); b=S.(fs{j}); a(ref)=b(is); D.(fs{j})=a;
end
for j=1:numel(fm)
    a=nan(height(D),1); b=M.(fm{j}); a(ref)=b(im); D.(fm{j})=a;
end
% Si una frontera no se detecta, no interpretarla como margen medido.
D.GainUpperMin(~ismember(D.ID,M.ID(M.FoundUpper)))=NaN;
D.GainUpperMin_dB(~ismember(D.ID,M.ID(M.FoundUpper)))=NaN;
D.DelayMin_ms(~ismember(D.ID,M.ID(M.FoundDelay)))=NaN;
D.RobustezDisponible=ref;
D.AhorroMedio_PA=100*(1-D.CosteMedio/D.CosteMedio(sr));
D.AhorroPico_PA=100*(1-D.CostePico/D.CostePico(sr));
D.DegradacionJ_pct=100*(D.Jmax-1);
D.DegradacionJE_pct=100*(D.JErelMax-1);
D.DegradacionJU_pct=100*(D.JUrelMax-1);
% No confundir max(J) con media de max(JErel) y max(JUrel).
assert(all(D.Jmax <= .5*(D.JErelMax+D.JUrelMax)+tol),'Inconsistencia en maximos.');
assert(max(abs([D.Jmax(sr),D.JErelMax(sr),D.JUrelMax(sr)]-1))<tol,'SR no normalizado.');
X={ [D.CosteMedio D.Jmax], [D.CostePico D.Jmax], ...
    [D.CosteMedio D.JErelMax D.JUrelMax] };
names={'Coste medio - Jmax','Coste pico - Jmax','Coste medio - JEmax - JUmax'};
for j=1:3
    assert(all(isfinite(X{j}(:))),'Objetivos no finitos.');
    D.(sprintf('Pareto%dTodos',j))=pa_front(X{j},true(height(D),1),tol);
    D.(sprintf('Pareto%dIL',j))=pa_front(X{j},ref,tol); % SR + IL, sin RegNT
end
% Las dos familias se analizan separadamente. No eliminar empates.
F=struct('Nombre',{},'Tabla',{}); R=table(); err=0;
for j=1:3
    for k=1:2
        if k==1, scope=true(height(D),1); fld=sprintf('Pareto%dTodos',j); tag='Todos';
        else, scope=ref; fld=sprintf('Pareto%dIL',j); tag='SR + IL'; end
        mask=D.(fld);
        err=err+pa_check(X{j},scope,mask,tol);
        z=find(mask); [~,o]=sortrows(X{j}(z,:)); z=z(o);
        F(end+1).Nombre=[names{j} ' | ' tag]; %#ok<AGROW>
        F(end).Tabla=D(z,:);
        ids=sprintf('%g,',D.ID(z)); ids=ids(1:end-1);
        R=[R;table({names{j}},{tag},nnz(scope),nnz(mask),{ids}, ...
            'VariableNames',{'Objetivos','Conjunto','NumCandidatos','NumNoDominados','IDs'})]; %#ok<AGROW>
    end
end
% Casos sinteticos: empate, dominacion, compromiso, tercera dimension.
Z=[1 2;1 2;2 2;2 1;3 3];
assert(isequal(pa_front(Z,true(5,1),tol),logical([1;1;0;1;0])));
Z=[1 2 3;1 3 2;2 3 3;1 2 3];
assert(isequal(pa_front(Z,true(4,1),tol),logical([1;1;0;1])));
assert(err==0,'Inconsistencia en dominacion.');
V=table(height(D),nnz(ref),nnz(nt),numel(F),err,tol,conError, ...
    'VariableNames',{'NumConfig','NumSR_IL','NumRegNT','NumFrentes','ErrorDominacion','TolRel','IncluyeError'});
end

function f=pa_front(X,scope,tol)
f=false(size(scope)); ids=find(scope);
for i=ids.'
    dominated=false;
    for j=ids.'
        if i~=j && pa_dominates(X(j,:),X(i,:),tol), dominated=true; break; end
    end
    f(i)=~dominated;
end
end
function yes=pa_dominates(a,b,tol)
% A domina B si no es peor en ningun objetivo y mejora al menos uno.
e=tol*max(1,max(abs(a),abs(b)));
yes=all(a<=b+e) && any(a<b-e);
end
function err=pa_check(X,scope,f,tol)
% Comprobacion independiente vectorizada de la definicion de dominacion.
ids=find(scope); err=nnz(f & ~scope);
for i=ids.'
    Y=X(ids,:); b=X(i,:);
    e=tol*max(1,max(abs(Y),abs(b)));
    dom=all(Y<=b+e,2)&any(Y<b-e,2);
    err=err+(f(i) ~= (~any(dom)));
end
end
function pa_plot(D)
% Los frentes son conjuntos discretos; no unir puntos para sugerir
% realizaciones intermedias no evaluadas.
colors=lines(6); cats={'SR','Modal speed','Static gain','CB coupling','Hankel HSV','RegNT'};
figure('Name','Pareto - average and peak arithmetic cost','Color','w');
for j=1:2
    subplot(1,2,j); hold on; grid on;
    if j==1, x=D.CosteMedio; xl='Average operations per T'; else, x=D.CostePico; xl='Peak operations per T'; end
    for k=1:numel(cats)
        ix=strcmp(D.Criterio,cats{k});
        scatter(x(ix),D.Jmax(ix),38,colors(k,:),'filled','DisplayName',cats{k});
    end
    m=D.(sprintf('Pareto%dTodos',j));
    scatter(x(m),D.Jmax(m),95,'k','o','LineWidth',1.2,'DisplayName','Non-dominated (all)');
    xlabel(xl); ylabel('Worst-case J'); legend('Location','best');
end
figure('Name','Pareto - independent tracking and control objectives','Color','w'); hold on; grid on;
for k=1:numel(cats)
    ix=strcmp(D.Criterio,cats{k});
    scatter3(D.CosteMedio(ix),D.JErelMax(ix),D.JUrelMax(ix),40,colors(k,:),'filled','DisplayName',cats{k});
end
m=D.Pareto3Todos;
scatter3(D.CosteMedio(m),D.JErelMax(m),D.JUrelMax(m),100,'k','o','LineWidth',1.2,'DisplayName','Non-dominated (all)');
xlabel('Average operations per T');ylabel('Worst-case normalized tracking error');zlabel('Worst-case normalized control effort');
view(40,25); legend('Location','best');
end
