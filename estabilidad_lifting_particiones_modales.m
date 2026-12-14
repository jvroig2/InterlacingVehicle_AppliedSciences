%% ESTABILIDAD LIFTED I2O2 PARA PARTICIONES MODALES GENERALES
% Ejecutar despues de la sintesis mu, con K y Pn en el workspace.
% Si barrerVelocidad_IL=true, se necesita tambien Punc (ureal vx).
% No se convierte K a funcion de transferencia.
% Arquitectura: salida antes de actualizar el estado, D rapido,
% un bloque modal lento activo por fase, una memoria escalar por bloque.
% Un par conjugado se trata como un bloque indivisible de dos estados.
% MATLAB R2016b o posterior (funciones locales al final del script).

%% 1. Opciones
Ts_IL = 0.01;
modo_IL = 'manual'; % 'manual' o 'automatico' (familia anterior de polos reales)
% Cada vector indica bloques lentos, EN ORDEN de actualizacion.
% [] = referencia SR. El resto de bloques son rapidos.
% N se deduce del numero de bloques, no del numero de estados.
% Ejemplos validos para el regulador actual (S1,...,S9):
particiones_IL = {[], [9 8], [9 8 6], [9 8 6 4], ...
    [9 8 6 4 3], [9 8 6 4 3 2], [9 8 6 4 3 2 1], ...
    [9 8 7 6], [9 8 7 6 5 4 3 2]};
% Las siete primeras configuraciones reproducen el ensayo anterior.
% Las dos ultimas son ejemplos nuevos con pares complejos lentos.
% En modo automatico se genera la familia antigua sin usar esta lista.
validarEscalar_IL = true; % comparar con la formulacion anterior si solo hay reales
barrerVelocidad_IL = true;   % barrido de velocidad activado
vel_IL = 4:0.2:20;
tolModal_IL = 1e-8;

assert(exist('K','var')==1 && exist('Pn','var')==1, ...
    'Ejecutar primero la sintesis mu: se necesitan K y Pn.');
assert(issiso(K) && issiso(Pn), 'Script para sistemas SISO.');
assert(any(strcmp(modo_IL,{'manual','automatico'})), 'Modo no reconocido.');

Kd_IL = c2d(ss(K),Ts_IL,'zoh');
Pd_IL = c2d(ss(Pn),Ts_IL,'zoh');
[Am_IL,Bm_IL,Cm_IL,Dm_IL,bloques_IL,errModal_IL,condV_IL] = ...
    il_real_modal(Kd_IL,tolModal_IL);
Km_IL = ss(Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL);

% Candidatos para el modo automatico anterior (solo reales positivos).
% En modo manual pueden seleccionarse tambien los bloques complejos.
candidatos_IL = find(arrayfun(@(b) numel(b.idx)==1 && ...
    isreal(b.polos) && b.polos>0, bloques_IL));
[~,orden_IL] = sort(arrayfun(@(b) real(b.polos), ...
    bloques_IL(candidatos_IL)),'descend');
candidatos_IL = candidatos_IL(orden_IL);

fprintf('\n--- Realizacion modal real de Kd ---\n');
fprintf('Orden = %d; bloques = %d; polos reales positivos = %d\n', ...
    size(Am_IL,1),numel(bloques_IL),numel(candidatos_IL));
fprintf('Residuo relativo de la transformacion = %.3e; cond(V) = %.3e\n', ...
    errModal_IL,condV_IL);
assert(max(abs(eig(Am_IL)))<1,'El regulador modal no es estable.');

% Verificacion numerica de equivalencia entrada-salida (sin polinomios).
wtest_IL = [0, logspace(-4,log10(0.999*pi/Ts_IL),150)];
g0_IL = freqresp(Kd_IL,wtest_IL);
gm_IL = freqresp(Km_IL,wtest_IL);
errFR_IL = max(abs(g0_IL(:)-gm_IL(:))./max(1,abs(g0_IL(:))));
fprintf('Error relativo escalado de respuesta frecuencial = %.3e\n',errFR_IL);
if errFR_IL > 1e-7
    error('La realizacion modal no reproduce Kd con suficiente precision.');
end
for ib_IL = 1:numel(bloques_IL)
    fprintf('S%d: ',ib_IL); disp(bloques_IL(ib_IL).polos(:).');
end
fprintf('Prioridad de bloques lentos (S_i): '); disp(candidatos_IL(:).');

%% 2. Estabilidad single-rate de referencia
[Ap_IL,Bp_IL,Cp_IL,Dp_IL] = ssdata(Pd_IL);
assert(norm(Dp_IL,inf)<1e-12,'Se requiere una planta estrictamente propia.');
[Ak_IL,Bk_IL,Ck_IL,Dk_IL] = ssdata(Kd_IL);
A_SR_IL = [Ap_IL-Bp_IL*Dk_IL*Cp_IL, Bp_IL*Ck_IL; ...
           -Bk_IL*Cp_IL,           Ak_IL];
rhoSR_IL = max(abs(eig(A_SR_IL)));
[~,PhiSRmodal_IL] = il_lift(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,{},1);
rhoSRmodal_IL = max(abs(eig(PhiSRmodal_IL)));
fprintf('\nRadio espectral SR original = %.12f\n',rhoSR_IL);
fprintf('Radio espectral SR modal    = %.12f\n',rhoSRmodal_IL);
assert(abs(rhoSR_IL-rhoSRmodal_IL)<1e-8,'Falla la validacion single-rate.');

%% 3. Seleccion de particiones y estabilidad nominal
nb_IL = numel(bloques_IL);
if strcmp(modo_IL,'automatico')
    particiones_IL = {[]};
    for N = 2:min(numel(candidatos_IL),nb_IL-1)
        particiones_IL{end+1} = candidatos_IL(1:N); %#ok<SAGROW>
    end
end
assert(iscell(particiones_IL) && ~isempty(particiones_IL), ...
    'particiones_IL debe ser una celda no vacia.');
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
    rap = setdiff(1:nb_IL,sel,'stable');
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
        etiquetas_IL{kN_IL} = sprintf('P%d (N=%d)',kN_IL,N);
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
tabla_IL = table(ID_IL,N_IL,listaLentos_IL,listaRapidos_IL,nFast_IL,nSlow_IL, ...
    ordenMedio_IL,ordenMax_IL,rho_IL,rhoT_IL,valido_IL,estable_IL,errorPaso_IL,errorEscalar_IL, ...
    'VariableNames',{'ID','N','Lentos','Rapidos','nFast','nSlow','nMedio','nMax','rhoPhi', ...
    'rhoEquivT','Valido','Estable','ErrorValidacion','ErrorEscalarAnterior'});
disp(tabla_IL)

figure('Name','Estabilidad nominal: particiones modales');
plot(ID_IL,rho_IL,'bo-','LineWidth',1.5); hold on
plot(ID_IL,rhoT_IL,'ks--','LineWidth',1.5);
plot([0.5 nN_IL+0.5],[1 1],'r--');
grid on; xlabel('Partition ID (interlacing factor N)'); ylabel('Spectral radius');
set(gca,'XTick',ID_IL,'XTickLabel',etiquetas_IL); xlim([0.5 nN_IL+0.5]);
legend('rho(Phi_N)','rho(Phi_N)^{1/N}','Stability limit','Location','best');

%% 4. Barrido de velocidad: regulador y particiones fijos
if barrerVelocidad_IL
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
    tablaVel_IL = table(ID_IL,N_IL,listaLentos_IL,rhoPeor_IL,rhoPeorT_IL,vxPeor_IL, ...
        vxInestables_IL,valido_IL,estableMalla_IL, ...
        'VariableNames',{'ID','N','Lentos','rhoPhiMax','rhoEquivTMax','vxPeor', ...
        'NumVelInestables','Valido','EstableEnMalla'});
    disp(tablaVel_IL)
    % Figura 1: radio espectral del metaperiodo (criterio algebraico).
    figure('Name','Interlacing: spectral radius over metaperiod'); hold on
    for kN_IL = validCols_IL.'
        plot(vel_IL,rhoVel_IL(:,kN_IL),'LineWidth',1.3, ...
            'DisplayName',etiquetas_IL{kN_IL});
    end
    plot([min(vel_IL) max(vel_IL)],[1 1],'r--','DisplayName','Stability limit');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Spectral radius of Phi_N');
    legend('Location','best');
    % Figura 2: comparacion de tasas asintoticas por periodo base.
    figure('Name','Interlacing: equivalent spectral radius per T'); hold on
    for kN_IL = validCols_IL.'
        plot(vel_IL,rhoVelT_IL(:,kN_IL),'LineWidth',1.3, ...
            'DisplayName',etiquetas_IL{kN_IL});
    end
    plot([min(vel_IL) max(vel_IL)],[1 1],'r--','DisplayName','Stability limit');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Equivalent spectral radius per T');
    legend('Location','best');
    % Figura 3: diferencia respecto de SR (escala ampliada).
    figure('Name','Interlacing: deviation from SR'); hold on
    for kN_IL = validCols_IL.'
        if N_IL(kN_IL)==1, continue; end
        plot(vel_IL,rhoVelT_IL(:,kN_IL)-rhoSRdirectVel_IL, ...
            'LineWidth',1.3,'DisplayName',etiquetas_IL{kN_IL});
    end
    plot([min(vel_IL) max(vel_IL)],[0 0],'k--','DisplayName','SR reference');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Difference in equivalent spectral radius');
    legend('Location','best');
    % Guardado opcional de resultados (descomentar si interesa):
    % save('barrido_velocidades_IL.mat','vel_IL','N_IL','rhoVel_IL', ...
    %     'rhoVelT_IL','rhoSRdirectVel_IL','tablaVel_IL','tabla_IL','resultados_IL','particiones_IL','bloques_IL');
    % writetable(tablaVel_IL,'tabla_estabilidad_velocidades_IL.csv');
end

%% FUNCIONES LOCALES
function [A,B,C,D,blocks,err,cv] = il_real_modal(sys,tol)
% Realizacion modal real a partir de una base de autovectores.
% Valida el condicionamiento y la aproximacion bloque diagonal.
[A0,B0,C0,D] = ssdata(sys);
[V0,L] = eig(A0); p = diag(L); n = numel(p);
used = false(n,1); tmp = struct('p',{},'V',{},'modulo',{});
tolPair = 1e-9;
for i=1:n
    if used(i), continue; end
    if abs(imag(p(i))) <= tolPair*max(1,abs(p(i)))
        v = V0(:,i); [~,im] = max(abs(v));
        v = real(v*exp(-1i*angle(v(im))));
        v = v/norm(v);
        tmp(end+1) = struct('p',real(p(i)),'V',v,'modulo',abs(p(i))); %#ok<AGROW>
        used(i)=true;
    else
        d = abs(p-conj(p(i))); d(used)=inf; d(i)=inf;
        [dm,j] = min(d);
        assert(dm < tolPair*max(1,abs(p(i))), 'Par conjugado no identificado.');
        if imag(p(i))>0, ip=i; else, ip=j; end
        v=V0(:,ip); Q=[real(v),imag(v)]; Q=Q/norm(Q,'fro');
        tmp(end+1)=struct('p',[p(ip);conj(p(ip))],'V',Q, ...
            'modulo',abs(p(ip))); %#ok<AGROW>
        used([i j])=true;
    end
end
[~,ord]=sort([tmp.modulo]); tmp=tmp(ord);
V=[tmp.V]; cv=cond(V);
assert(isfinite(cv) && cv<1e10, ...
    'Base modal mal condicionada: usar una descomposicion modal mas robusta.');
Af=real(V\(A0*V)); B=real(V\B0); C=real(C0*V);
A=zeros(n); blocks=struct('idx',{},'polos',{}); offset=0;
for k=1:numel(tmp)
    d=size(tmp(k).V,2); ii=offset+(1:d);
    A(ii,ii)=Af(ii,ii);
    blocks(k).idx=ii; blocks(k).polos=eig(A(ii,ii));
    offset=offset+d;
end
err=norm(A0*V-V*A,'fro')/max(1,norm(A0*V,'fro'));
off=norm(Af-A,'fro')/max(1,norm(Af,'fro'));
assert(err<tol && off<tol,'No se ha obtenido una realizacion bloque diagonal precisa.');
end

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
