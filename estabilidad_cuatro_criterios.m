%% ESTABILIDAD DE LAS PARTICIONES SEGUN LOS CUATRO RANKINGS MODALES
% Ejecutar despues de indicadores_ranking_modal.m.
% Reutiliza EXACTAMENTE las matrices modales ya validadas; no resintetiza.
% Una etapa lenta por bloque (real o par conjugado). D siempre rapido.
% Los primeros nb-N bloques del ranking son rapidos; los N restantes
% se actualizan en orden de prioridad decreciente (orden del ranking).
% MATLAB R2016b o posterior; Control System y Robust Control Toolbox.

%% 1. Opciones
N_criterios_IL = 4:8;
vel_IL = 4:0.2:20; % m/s; usar 4:0.01:20 para malla final
exportarCriterios_IL = false;
figurasCriterios_IL = true;
validarEscalar_IL = true;

assert(exist('rankings_IL','var')==1 && exist('tabla_modal_IL','var')==1, ...
    'Ejecutar primero indicadores_ranking_modal.m.');
assert(exist('Kd_IL','var')==1 && exist('Am_IL','var')==1 && ...
    exist('Bm_IL','var')==1 && exist('Cm_IL','var')==1 && ...
    exist('Dm_IL','var')==1 && exist('bloques_IL','var')==1 && ...
    exist('Ts_IL','var')==1 && exist('Pn','var')==1 && exist('Punc','var')==1, ...
    'Se necesitan las matrices del lifting validado, Pn y Punc.');
assert(abs(Ts_IL-0.01)<1e-12 && abs(Kd_IL.Ts-Ts_IL)<1e-12, ...
    'Periodo de muestreo incoherente.');
nb_IL = numel(bloques_IL);
assert(all(N_criterios_IL>=2 & N_criterios_IL<nb_IL & ...
    N_criterios_IL==floor(N_criterios_IL)) && ...
    numel(unique(N_criterios_IL))==numel(N_criterios_IL),'N no admisibles.');
assert(height(tabla_modal_IL)==nb_IL,'Tabla modal incompatible.');
for i=1:nb_IL
    ii=bloques_IL(i).idx;
    assert(abs(max(abs(eig(Am_IL(ii,ii))))-tabla_modal_IL.ModuloP(i))<1e-10, ...
        'Numeracion modal incompatible con los rankings.');
end
Pd_IL = c2d(ss(Pn),Ts_IL,'zoh');
[Ak_IL,Bk_IL,Ck_IL,Dk_IL] = ssdata(Kd_IL);
[Ap_IL,Bp_IL,Cp_IL,Dp_IL] = ssdata(Pd_IL);
assert(norm(Dp_IL,inf)<1e-12,'Se requiere una planta estrictamente propia.');
A_SR_IL = [Ap_IL-Bp_IL*Dk_IL*Cp_IL, Bp_IL*Ck_IL; -Bk_IL*Cp_IL, Ak_IL];
rhoSR_IL = max(abs(eig(A_SR_IL)));
[~,PhiSRmodal_IL] = il_lift(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,{},1);
assert(abs(max(abs(eig(PhiSRmodal_IL)))-rhoSR_IL)<1e-8,'Falla validacion SR.');

%% 2. Particiones reproducibles, una etapa por bloque lento
campos_CR = {'velocidad','ganancia','acoplamiento','hankel'};
nombres_CR = {'Modal speed','Static gain','CB coupling','Hankel HSV'};
particiones_IL = {[]};
criterio_IL = {'SR'};
prioridadRapida_IL = {1:nb_IL};
for c=1:numel(campos_CR)
    rank = rankings_IL.(campos_CR{c}); rank=rank(:).';
    assert(isequal(sort(rank),1:nb_IL),'Ranking no es una permutacion valida.');
    for N=N_criterios_IL(:).'
        particiones_IL{end+1}=rank(nb_IL-N+1:end); %#ok<SAGROW>
        prioridadRapida_IL{end+1}=rank(1:nb_IL-N); %#ok<SAGROW>
        criterio_IL{end+1}=nombres_CR{c}; %#ok<SAGROW>
    end
end
criterio_IL=criterio_IL(:);
assert(numel(particiones_IL)==1+4*numel(N_criterios_IL));

%% 3. Estabilidad nominal
nN_IL = numel(particiones_IL);
N_IL = zeros(nN_IL,1); etiquetas_IL = cell(nN_IL,1);
listaLentos_IL = cell(nN_IL,1); listaRapidos_IL = cell(nN_IL,1);
nFast_IL = nan(nN_IL,1); nSlow_IL = nan(nN_IL,1);
ordenMedio_IL = nan(nN_IL,1); ordenMax_IL = nan(nN_IL,1);
rho_IL = nan(nN_IL,1); rhoT_IL = nan(nN_IL,1);
valido_IL = true(nN_IL,1); estable_IL = false(nN_IL,1);
errorPaso_IL = nan(nN_IL,1); errorEscalar_IL = nan(nN_IL,1);
resultados_IL = struct([]);
for kN_IL = 1:nN_IL
    sel = particiones_IL{kN_IL};
    assert(isnumeric(sel) && isreal(sel) && (isempty(sel) || isvector(sel)) && ...
        all(isfinite(sel(:))) && all(sel(:)==floor(sel(:))) && ...
        all(sel(:)>=1 & sel(:)<=nb_IL), 'Indices de bloque invalidos en particion %d.',kN_IL);
    sel = sel(:).';
    assert(numel(unique(sel))==numel(sel), 'Bloque repetido en particion %d.',kN_IL);
    assert(numel(sel)<nb_IL,'Debe quedar al menos un bloque rapido.');
    N = max(1,numel(sel)); N_IL(kN_IL)=N;
    rap = prioridadRapida_IL{kN_IL};
    assert(isequal(sort([rap sel]),1:nb_IL),'Particion incompleta.');
    slowGroups = arrayfun(@(i) bloques_IL(i).idx,sel,'UniformOutput',false);
    idxSlow = [slowGroups{:}];
    dimensiones = cellfun(@numel,slowGroups);
    [F,Phi,errPaso] = il_lift(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,slowGroups,N);
    rho = max(abs(eig(Phi)));
    ns = numel(idxSlow);
    nFast_IL(kN_IL) = size(Am_IL,1)-ns;
    nSlow_IL(kN_IL) = ns;
    ordenMedio_IL(kN_IL) = nFast_IL(kN_IL)+ns/N;
    ordenMax_IL(kN_IL) = nFast_IL(kN_IL)+max([0 dimensiones]);
    rho_IL(kN_IL) = rho; rhoT_IL(kN_IL) = rho^(1/N);
    estable_IL(kN_IL) = rho<1; errorPaso_IL(kN_IL) = errPaso;
    if isempty(sel)
        listaLentos_IL{kN_IL} = '-'; etiquetas_IL{kN_IL} = 'SR';
    else
        listaLentos_IL{kN_IL} = strtrim(sprintf('S%d ',sel));
        etiquetas_IL{kN_IL} = sprintf('%s N=%d',criterio_IL{kN_IL},N);
    end
    listaRapidos_IL{kN_IL} = strtrim(sprintf('S%d ',rap));
    if validarEscalar_IL && all(dimensiones==1)
        % Mismo orden de estados y memorias que en el programa anterior.
        [~,PhiOld] = il_lift_escalar_anterior(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL, ...
            idxSlow,N,1:numel(sel));
        errorEscalar_IL(kN_IL) = norm(Phi-PhiOld,inf)/max(1,norm(PhiOld,inf));
        assert(errorEscalar_IL(kN_IL)<1e-8,'Falla equivalencia con lifting escalar anterior.');
    end
    if N==1
        assert(abs(rho-rhoSR_IL)<1e-8,'N=1 debe recuperar SR.');
    end
    resultados_IL(kN_IL).N = N;
    resultados_IL(kN_IL).criterio = criterio_IL{kN_IL};
    resultados_IL(kN_IL).bloquesLentos = sel;
    resultados_IL(kN_IL).bloquesRapidos = rap;
    resultados_IL(kN_IL).polosLentos = eig(Am_IL(idxSlow,idxSlow));
    resultados_IL(kN_IL).idxSlow = idxSlow;
    resultados_IL(kN_IL).slowGroups = slowGroups;
    resultados_IL(kN_IL).fases = 0:numel(sel)-1;
    resultados_IL(kN_IL).F = F;
    resultados_IL(kN_IL).Phi = Phi;
    resultados_IL(kN_IL).polosLifted = eig(Phi);
    fprintf('\n%s: lentos %s; rapidos %s\n',etiquetas_IL{kN_IL}, ...
        listaLentos_IL{kN_IL},listaRapidos_IL{kN_IL});
    fprintf('rho(Phi)=%.12f; rho equivalente T=%.12f; estable=%d\n', ...
        rho,rhoT_IL(kN_IL),estable_IL(kN_IL));
    if abs(rho-1)<1e-8
        warning('Particion %d: radio espectral muy proximo a 1; revisar precision.',kN_IL);
    end
end

ID_IL=(1:nN_IL).';
tabla_IL = table(ID_IL,criterio_IL,N_IL,listaLentos_IL,listaRapidos_IL,nFast_IL,nSlow_IL, ...
    ordenMedio_IL,ordenMax_IL,rho_IL,rhoT_IL,valido_IL,estable_IL,errorPaso_IL,errorEscalar_IL, ...
    'VariableNames',{'ID','Criterio','N','Lentos','Rapidos','nFast','nSlow','nMedio','nMax','rhoPhi', ...
    'rhoEquivT','Valido','Estable','ErrorValidacion','ErrorEscalarAnterior'});
disp(tabla_IL)


%% 4. Barrido de velocidades
    assert(exist('Punc','var')==1,'Se necesita Punc con el parametro vx.');
    assert(all(isfinite(vel_IL)) && all(vel_IL>=4 & vel_IL<=20), ...
        'La malla de velocidades debe estar dentro de [4,20] m/s.');
    vel_IL = unique([vel_IL(:); 10]); % incluir siempre la planta nominal
    nv_IL = numel(vel_IL);
    rhoVel_IL = nan(nv_IL,nN_IL);
    rhoVelT_IL = nan(nv_IL,nN_IL);
    rhoSRdirectVel_IL = nan(nv_IL,1);
    validCols_IL = find(valido_IL);
    for kv = 1:nv_IL
        % Usar la incertidumbre parametrica original, no la cubierta Pr.
        Pv = usubs(Punc,'vx',vel_IL(kv));
        Pdv = c2d(ss(Pv),Ts_IL,'zoh');
        [Apv,Bpv,Cpv,Dpv] = ssdata(Pdv);
        assert(norm(Dpv,inf)<1e-12,'Planta no estrictamente propia.');
        % Referencia SR independiente en coordenadas originales.
        AvSR = [Apv-Bpv*Dk_IL*Cpv, Bpv*Ck_IL; -Bk_IL*Cpv, Ak_IL];
        rhoSRdirectVel_IL(kv) = max(abs(eig(AvSR)));
        for kN_IL = validCols_IL.'
            rr = resultados_IL(kN_IL);
            % Mantener exactamente la seleccion y fase nominales.
            [~,Phi] = il_lift(Pdv,Am_IL,Bm_IL,Cm_IL,Dm_IL, ...
                rr.slowGroups,rr.N);
            rhoVel_IL(kv,kN_IL) = max(abs(eig(Phi)));
            rhoVelT_IL(kv,kN_IL) = rhoVel_IL(kv,kN_IL)^(1/rr.N);
        end
    end
    % Validaciones cruzadas: N=1 en toda la malla y Vx=10 para todo N.
    iSR_IL = find(N_IL(:)==1 & valido_IL);
    if ~isempty(iSR_IL)
        errSRVel_IL = max(max(abs(bsxfun(@minus,rhoVel_IL(:,iSR_IL),rhoSRdirectVel_IL))));
        fprintf('Error maximo SR modal vs SR original en la malla: %.3e\n',errSRVel_IL);
        assert(errSRVel_IL<1e-8,'Falla la validacion SR en la malla.');
    end
    iNom_IL = find(vel_IL==10,1);
    errNomVel_IL = max(abs(rhoVel_IL(iNom_IL,validCols_IL).'-rho_IL(validCols_IL)));
    fprintf('Error maximo al recuperar Vx=10: %.3e\n',errNomVel_IL);
    assert(errNomVel_IL<1e-8,'El barrido no recupera los resultados nominales.');
    rhoPeor_IL = nan(nN_IL,1); rhoPeorT_IL = nan(nN_IL,1);
    vxPeor_IL = nan(nN_IL,1); vxInestables_IL = nan(nN_IL,1);
    estableMalla_IL = false(nN_IL,1);
    for kN_IL = validCols_IL.'
        [rhoPeor_IL(kN_IL),iv] = max(rhoVel_IL(:,kN_IL));
        rhoPeorT_IL(kN_IL) = rhoVelT_IL(iv,kN_IL);
        vxPeor_IL(kN_IL) = vel_IL(iv);
        vxInestables_IL(kN_IL) = sum(rhoVel_IL(:,kN_IL)>=1);
        estableMalla_IL(kN_IL) = all(isfinite(rhoVel_IL(:,kN_IL))) && ...
            all(rhoVel_IL(:,kN_IL)<1);
    end
    tablaVel_IL = table(ID_IL,criterio_IL,N_IL,listaLentos_IL,rhoPeor_IL,rhoPeorT_IL,vxPeor_IL, ...
        vxInestables_IL,valido_IL,estableMalla_IL, ...
        'VariableNames',{'ID','Criterio','N','Lentos','rhoPhiMax','rhoEquivTMax','vxPeor', ...
        'NumVelInestables','Valido','EstableEnMalla'});
    disp(tablaVel_IL)

%% 5. Tabla conjunta para seleccionar configuraciones del articulo
reduccion_CR = 100*(1-ordenMedio_IL/size(Am_IL,1));
tablaCriterios_IL = table(ID_IL,criterio_IL,N_IL,listaRapidos_IL,listaLentos_IL, ...
    nFast_IL,nSlow_IL,ordenMedio_IL,ordenMax_IL,reduccion_CR,rho_IL,rhoT_IL, ...
    rhoPeor_IL,rhoPeorT_IL,vxPeor_IL,vxInestables_IL,estable_IL,estableMalla_IL, ...
    'VariableNames',{'ID','Criterio','N','Rapidos','Lentos','nFast','nSlow', ...
    'nMedio','nMax','ReduccionPct','rhoPhi','rhoEquivT','rhoPhiMax','rhoEquivTMax', ...
    'vxPeor','NumVelInestables','EstableNominal','EstableEnMalla'});
fprintf('\n--- RESUMEN CUATRO CRITERIOS ---\n');
disp(tablaCriterios_IL)
fprintf('Casos estables en malla: %d / %d\n', ...
    sum(rhoVel_IL(:)<1),numel(rhoVel_IL));
% Tablas matriciales (filas N, columnas criterio): faciles de llevar al paper.
rhoNom_CR=zeros(numel(N_criterios_IL),4); rhoMax_CR=rhoNom_CR;
rhoEq_CR=rhoNom_CR; nMedio_CR=rhoNom_CR;
for c=1:4
    ids=find(strcmp(criterio_IL,nombres_CR{c}));
    rhoNom_CR(:,c)=rho_IL(ids); %#ok<SAGROW>
    rhoMax_CR(:,c)=rhoPeor_IL(ids); %#ok<SAGROW>
    rhoEq_CR(:,c)=rhoPeorT_IL(ids); %#ok<SAGROW>
    nMedio_CR(:,c)=ordenMedio_IL(ids); %#ok<SAGROW>
end
cols_CR={'N','Velocidad','Ganancia','CB','HSV'};
tablaRhoNominal_IL=array2table([N_criterios_IL(:),rhoNom_CR], 'VariableNames',cols_CR);
tablaRhoMax_IL=array2table([N_criterios_IL(:),rhoMax_CR], 'VariableNames',cols_CR);
tablaRhoEquivMax_IL=array2table([N_criterios_IL(:),rhoEq_CR], 'VariableNames',cols_CR);
tablaOrdenMedio_IL=array2table([N_criterios_IL(:),nMedio_CR], 'VariableNames',cols_CR);
disp(tablaRhoNominal_IL); disp(tablaRhoMax_IL);
disp(tablaRhoEquivMax_IL); disp(tablaOrdenMedio_IL);

%% 6. Figuras agrupadas por criterio (en vez de 21 curvas juntas)
if figurasCriterios_IL
    figure('Name','Worst-case equivalent spectral radius'); hold on
    plot(N_criterios_IL(:),rhoEq_CR,'o-','LineWidth',1.3);
    plot([min(N_criterios_IL) max(N_criterios_IL)],[rhoPeorT_IL(1) rhoPeorT_IL(1)],'k--');
    plot([min(N_criterios_IL) max(N_criterios_IL)],[1 1],'r--'); grid on; xlabel('Interlacing factor N'); ylabel('Worst-case equivalent spectral radius');
    legend([nombres_CR,{'SR','Stability limit'}],'Location','best');
    figure('Name','Mean update order');
    plot(N_criterios_IL(:),nMedio_CR,'o-','LineWidth',1.3); grid on;
    xlabel('Interlacing factor N'); ylabel('Mean update order'); legend(nombres_CR,'Location','best');
    figure('Name','Equivalent spectral radius versus velocity');
    for c=1:4
        subplot(2,2,c); hold on
        ids=find(strcmp(criterio_IL,nombres_CR{c}));
        plot(vel_IL,rhoVelT_IL(:,1),'k--','DisplayName','SR');
        for id=ids(:).'
            plot(vel_IL,rhoVelT_IL(:,id),'LineWidth',1.1,'DisplayName',sprintf('N=%d',N_IL(id)));
        end
        plot([min(vel_IL) max(vel_IL)],[1 1],'r--','HandleVisibility','off'); grid on; title(nombres_CR{c});
        xlabel('Longitudinal velocity (m/s)'); ylabel('Equivalent spectral radius'); legend('Location','best');
    end
end
if exportarCriterios_IL
    writetable(tablaCriterios_IL,'estabilidad_cuatro_criterios.csv');
    writetable(tablaRhoNominal_IL,'rho_nominal_cuatro_criterios.csv');
    writetable(tablaRhoMax_IL,'rho_max_cuatro_criterios.csv');
    save('estabilidad_cuatro_criterios.mat','tablaCriterios_IL','tablaRhoNominal_IL', ...
        'tablaRhoMax_IL','tablaRhoEquivMax_IL','tablaOrdenMedio_IL','tabla_IL','tablaVel_IL', ...
        'resultados_IL','particiones_IL','criterio_IL','vel_IL','rhoVel_IL','rhoVelT_IL', ...
        'Am_IL','Bm_IL','Cm_IL','Dm_IL','bloques_IL','Ts_IL','rankings_IL','Kd_IL','Pd_IL');
end

%% FUNCIONES LOCALES: sin cambios respecto al script validado
function [F,Phi,errMax] = il_lift(Pd,A,B,C,D,groups,N)
% groups{j} contiene TODOS los indices de estado del bloque de la fase j.
% X=[xp; xc_modal; h]; una memoria escalar por bloque (salida SISO).
% I2O2: salida anterior a actualizacion, aplicada en la fase activa.
[Ap,Bp,Cp,Dp]=ssdata(Pd);
assert(norm(Dp,inf)<1e-12,'La planta debe ser estrictamente propia.');
np=size(Ap,1); nc=size(A,1); ng=numel(groups); nx=np+nc+ng;
assert((ng==0 && N==1) || ng==N,'Una etapa por bloque modal lento.');
ip=1:np; ic=np+(1:nc); ih=np+nc+(1:ng);
slow=[groups{:}]; fast=setdiff(1:nc,slow,'stable');
E=zeros(1,nx); E(ip)=-Cp;
% Rediscretizacion ZOH por bloque. No invertir I-A ni usar polinomios.
AN=cell(1,ng); BN=cell(1,ng);
for q=1:ng
    ii=groups{q}; Ai=A(ii,ii); Bi=B(ii);
    AA=eye(numel(ii)); BB=zeros(numel(ii),1);
    for k=1:N
        AA=Ai*AA; BB=Ai*BB+Bi;
    end
    AN{q}=AA; BN{q}=BB;
end
F=cell(1,N); Phi=eye(nx); errMax=0;
for j=1:N
    U=D*E; U(ic(fast))=U(ic(fast))+C(fast);
    U(ih)=1; % salidas lentas retenidas antes de la fase
    if ng>0
        ii=groups{j}; U(ih(j))=0;
        U(ic(ii))=U(ic(ii))+C(ii);
    end
    M=eye(nx);
    M(ip,:)=Bp*U; M(ip,ip)=M(ip,ip)+Ap;
    M(ic(fast),:)=B(fast)*E;
    M(ic(fast),ic(fast))=M(ic(fast),ic(fast))+A(fast,fast);
    if ng>0
        M(ic(ii),:)=BN{j}*E;
        M(ic(ii),ic(ii))=M(ic(ii),ic(ii))+AN{j};
        M(ih(j),:)=0; M(ih(j),ic(ii))=C(ii);
    end
    F{j}=M; Phi=M*Phi;
    if nargout>2
        for k=1:nx
            x=zeros(nx,1); x(k)=1;
            y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j);
            errMax=max(errMax,norm(M*x-y,inf)/max(1,norm(y,inf)));
        end
    end
end
if nargout>2
    % Validar todas las columnas del producto, por recurrencia independiente.
    for k=1:nx
        x=zeros(nx,1); x(k)=1; y=x;
        for j=1:N
            y=il_direct_step(y,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j);
        end
        errMax=max(errMax,norm(Phi*x-y,inf)/max(1,norm(y,inf)));
    end
    assert(errMax<1e-9,'Falla la validacion del modelo lifted.');
end
end

function y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j)
% Recurrencia independiente: avanzar N pasos con entrada constante.
np=size(Ap,1); nc=size(A,1); xp=x(1:np);
xc=x(np+(1:nc)); h=x(np+nc+1:end);
e=-Cp*xp; xnew=xc; hnew=h;
if ~isempty(groups)
    ii=groups{j}; hnew(j)=C(ii)*xc(ii); v=xc(ii);
    for k=1:N, v=A(ii,ii)*v+B(ii)*e; end
    xnew(ii)=v;
end
u=C(fast)*xc(fast)+D*e+sum(hnew);
xnew(fast)=A(fast,fast)*xc(fast)+B(fast)*e;
y=[Ap*xp+Bp*u; xnew; hnew];
end

% Referencia escalar del programa anterior, conservada para regresion.
function [F,Phi,errMax] = il_lift_escalar_anterior(Pd,A,B,C,D,slow,N,fases)
% Estado aumentado: X=[xp; xc_modal; h] (xc incluye rapidos y lentos).
% h(i) es la contribucion retenida del bloque lento i, antes de la fase.
[Ap,Bp,Cp,Dp]=ssdata(Pd);
assert(norm(Dp,inf)<1e-12,'La planta debe ser estrictamente propia.');
np=size(Ap,1); nc=size(A,1); ns=numel(slow); nx=np+nc+ns;
ip=1:np; ic=np+(1:nc); ih=np+nc+(1:ns);
fast=setdiff(1:nc,slow,'stable');
E=zeros(1,nx); E(ip)=-Cp;
F=cell(1,N); Phi=eye(nx); errMax=0;
for j=1:N
    activos=find(fases==j);
    % u(k)=U*X(k), calculado con estados ANTES de actualizar.
    U=D*E; U(ic(fast))=U(ic(fast))+C(fast);
    U(ih)=1; % contribuciones lentas antiguas
    for q=activos
        U(ih(q))=0; % sustituir la contribucion retenida por la nueva
        U(ic(slow(q)))=U(ic(slow(q)))+C(slow(q));
    end
    M=eye(nx);
    % Planta: xp+ = Ap*xp+Bp*u
    M(ip,:)=Bp*U; M(ip,ip)=M(ip,ip)+Ap;
    % Parte rapida: xf+ = Af*xf+Bf*e
    M(ic(fast),:)=B(fast)*E;
    M(ic(fast),ic(fast))=M(ic(fast),ic(fast))+A(fast,fast);
    % Parte lenta: avanzar un periodo NT cuando corresponde; retener si no.
    for q=activos
        i=slow(q); p=A(i,i);
        suma=0;
        for k=1:N, suma=p*suma+1; end % estable incluso si p ~ 1
        M(ic(i),:)=(suma*B(i))*E;
        M(ic(i),ic(i))=M(ic(i),ic(i))+p^N;
        M(ih(q),:)=0; M(ih(q),ic(i))=C(i);
    end
    F{j}=M;
    Phi=M*Phi; % orden cronologico: F_N-1 ... F_0
    % Validacion independiente por recurrencia sobre todos los vectores base.
    % Se evita reutilizar las filas de M para obtener el paso directo.
    if nargout>2
        for k=1:nx
            x=zeros(nx,1); x(k)=1;
            y=il_direct_step_escalar_anterior(x,Ap,Bp,Cp,A,B,C,D,slow,fast,N,activos);
            errMax=max(errMax,norm(M*x-y,inf)/max(1,norm(y,inf)));
        end
    end
end
if nargout>2
    % Comprobar tambien un metaperiodo completo con la recurrencia directa.
    x=sin((1:nx)'); y=x;
    for j=1:N
        y=il_direct_step_escalar_anterior(y,Ap,Bp,Cp,A,B,C,D,slow,fast,N,find(fases==j));
    end
    errMax=max(errMax,norm(Phi*x-y,inf)/max(1,norm(y,inf)));
    assert(errMax<1e-9,'Falla la validacion del modelo lifted.');
end
end

function y=il_direct_step_escalar_anterior(x,Ap,Bp,Cp,A,B,C,D,slow,fast,N,activos)
% Recurrencia independiente, para validar cada fase y el metaperiodo.
np=size(Ap,1); nc=size(A,1); xp=x(1:np);
xc=x(np+(1:nc)); h=x(np+nc+1:end);
e=-Cp*xp; xnew=xc; hnew=h;
for q=activos
    i=slow(q); hnew(q)=C(i)*xc(i);
    v=xc(i);
    % N iteraciones a T con e constante = rediscretizacion ZOH exacta.
    for k=1:N, v=A(i,i)*v+B(i)*e; end
    xnew(i)=v;
end
u=C(fast)*xc(fast)+D*e+sum(hnew);
xnew(fast)=A(fast,fast)*xc(fast)+B(fast)*e;
y=[Ap*xp+Bp*u; xnew; hnew];
end
