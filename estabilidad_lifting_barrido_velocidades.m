%% ESTABILIDAD LIFTED DEL INTERLACING I2O2
% Ejecutar despues de la sintesis mu, con K y Pn en el workspace.
% Si barrerVelocidad_IL=true, se necesita tambien Punc (ureal vx).
% No se convierte K a funcion de transferencia.
% Arquitectura: salida antes de actualizar el estado, D rapido,
% un grupo lento activo por fase, memoria de cada contribucion lenta.
% MATLAB R2016b o posterior (funciones locales al final del script).

%% 1. Opciones
Ts_IL = 0.01;
N_IL = 1:7;                 % N=1: referencia single-rate (sin lentos)
nLentosFijo_IL = [];         % []: N polos lentos; 7: siete lentos para todo N>1
barrerVelocidad_IL = true;   % barrido de velocidad activado
vel_IL = 4:0.2:20;
tolModal_IL = 1e-8;

assert(exist('K','var')==1 && exist('Pn','var')==1, ...
    'Ejecutar primero la sintesis mu: se necesitan K y Pn.');
assert(issiso(K) && issiso(Pn), 'Script para sistemas SISO.');
assert(all(N_IL >= 1 & N_IL == floor(N_IL)), 'N debe ser entero positivo.');

Kd_IL = c2d(ss(K),Ts_IL,'zoh');
Pd_IL = c2d(ss(Pn),Ts_IL,'zoh');
[Am_IL,Bm_IL,Cm_IL,Dm_IL,bloques_IL,errModal_IL,condV_IL] = ...
    il_real_modal(Kd_IL,tolModal_IL);
Km_IL = ss(Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL);

% Solo bloques de orden 1, con polos reales estrictamente positivos.
% Cada bloque complejo conjugado se mantiene indivisible y rapido.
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
[~,PhiSRmodal_IL] = il_lift(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,[],1,[]);
rhoSRmodal_IL = max(abs(eig(PhiSRmodal_IL)));
fprintf('\nRadio espectral SR original = %.12f\n',rhoSR_IL);
fprintf('Radio espectral SR modal    = %.12f\n',rhoSRmodal_IL);
assert(abs(rhoSR_IL-rhoSRmodal_IL)<1e-8,'Falla la validacion single-rate.');

%% 3. Barrido en N
nN_IL = numel(N_IL);
nFast_IL = nan(nN_IL,1); nSlow_IL = nan(nN_IL,1);
ordenMedio_IL = nan(nN_IL,1); ordenMax_IL = nan(nN_IL,1);
rho_IL = nan(nN_IL,1); rhoT_IL = nan(nN_IL,1);
valido_IL = false(nN_IL,1); estable_IL = false(nN_IL,1);
errorPaso_IL = nan(nN_IL,1);
resultados_IL = struct([]);
for kN_IL = 1:nN_IL
    N = N_IL(kN_IL);
    if N==1
        ns = 0;  % referencia SR independiente de la opcion de lentos fijos
    elseif isempty(nLentosFijo_IL)
        ns = N;
    else
        ns = nLentosFijo_IL;
    end
    if ns > numel(candidatos_IL) || (N>1 && ns<N) || ns<0 || ns~=floor(ns)
        fprintf('N=%d omitido: no hay suficientes polos lentos admisibles.\n',N);
        continue
    end
    sel = candidatos_IL(1:ns);
    idxSlow = [bloques_IL(sel).idx];
    % Fase 0 corresponde al polo mas proximo a +1.
    % Si hay mas modos lentos que fases, se reparten ciclicamente.
    fases = mod(0:ns-1,N)+1;  % indices MATLAB: fase fisica j = fases-1
    [F,Phi,errPaso] = il_lift(Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,idxSlow,N,fases);
    rho = max(abs(eig(Phi)));
    nFast_IL(kN_IL) = size(Am_IL,1)-ns;
    nSlow_IL(kN_IL) = ns;
    ordenMedio_IL(kN_IL) = nFast_IL(kN_IL)+ns/N;
    carga = arrayfun(@(j) sum(fases==j),1:N);
    ordenMax_IL(kN_IL) = nFast_IL(kN_IL)+max(carga);
    rho_IL(kN_IL) = rho;
    rhoT_IL(kN_IL) = rho^(1/N);
    valido_IL(kN_IL) = true;
    estable_IL(kN_IL) = rho<1;
    errorPaso_IL(kN_IL) = errPaso;
    resultados_IL(kN_IL).N = N;
    resultados_IL(kN_IL).bloquesLentos = sel;
    resultados_IL(kN_IL).polosLentos = diag(Am_IL(idxSlow,idxSlow));
    resultados_IL(kN_IL).idxSlow = idxSlow;
    resultados_IL(kN_IL).fases = fases-1;
    resultados_IL(kN_IL).F = F;
    resultados_IL(kN_IL).Phi = Phi;
    resultados_IL(kN_IL).polosLifted = eig(Phi);
    fprintf('\nN=%d, bloques lentos S_i: ',N); disp(sel(:).');
    fprintf('rho(Phi)=%.12f; rho equivalente T=%.12f; estable=%d\n', ...
        rho,rhoT_IL(kN_IL),estable_IL(kN_IL));
    if abs(rho-1)<1e-8
        warning('N=%d: radio espectral muy proximo a 1; revisar precision.',N);
    end
end

tabla_IL = table(N_IL(:),nFast_IL,nSlow_IL,ordenMedio_IL,ordenMax_IL, ...
    rho_IL,rhoT_IL,valido_IL,estable_IL,errorPaso_IL, ...
    'VariableNames',{'N','nFast','nSlow','nMedio','nMax','rhoPhi', ...
    'rhoEquivT','Valido','Estable','ErrorValidacion'});
disp(tabla_IL)

figure('Name','Estabilidad nominal del interlacing');
plot(N_IL,rho_IL,'bo-','LineWidth',1.5); hold on
plot(N_IL,rhoT_IL,'ks--','LineWidth',1.5);
plot([min(N_IL) max(N_IL)],[1 1],'r--');
grid on; xlabel('Interlacing factor N'); ylabel('Spectral radius');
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
                rr.idxSlow,rr.N,rr.fases+1);
            rhoVel_IL(kv,kN_IL) = max(abs(eig(Phi)));
            rhoVelT_IL(kv,kN_IL) = rhoVel_IL(kv,kN_IL)^(1/rr.N);
        end
    end
    % Validaciones cruzadas: N=1 en toda la malla y Vx=10 para todo N.
    iSR_IL = find(N_IL(:)==1 & valido_IL,1);
    if ~isempty(iSR_IL)
        errSRVel_IL = max(abs(rhoVel_IL(:,iSR_IL)-rhoSRdirectVel_IL));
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
    tablaVel_IL = table(N_IL(:),rhoPeor_IL,rhoPeorT_IL,vxPeor_IL, ...
        vxInestables_IL,valido_IL,estableMalla_IL, ...
        'VariableNames',{'N','rhoPhiMax','rhoEquivTMax','vxPeor', ...
        'NumVelInestables','Valido','EstableEnMalla'});
    disp(tablaVel_IL)
    % Figura 1: radio espectral del metaperiodo (criterio algebraico).
    figure('Name','Interlacing: spectral radius over metaperiod'); hold on
    for kN_IL = validCols_IL.'
        plot(vel_IL,rhoVel_IL(:,kN_IL),'LineWidth',1.3, ...
            'DisplayName',sprintf('N=%d',N_IL(kN_IL)));
    end
    plot([min(vel_IL) max(vel_IL)],[1 1],'r--','DisplayName','Stability limit');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Spectral radius of Phi_N');
    legend('Location','best');
    % Figura 2: comparacion de tasas asintoticas por periodo base.
    figure('Name','Interlacing: equivalent spectral radius per T'); hold on
    for kN_IL = validCols_IL.'
        plot(vel_IL,rhoVelT_IL(:,kN_IL),'LineWidth',1.3, ...
            'DisplayName',sprintf('N=%d',N_IL(kN_IL)));
    end
    plot([min(vel_IL) max(vel_IL)],[1 1],'r--','DisplayName','Stability limit');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Equivalent spectral radius per T');
    legend('Location','best');
    % Figura 3: diferencia respecto de SR (escala ampliada).
    figure('Name','Interlacing: deviation from SR'); hold on
    for kN_IL = validCols_IL.'
        if N_IL(kN_IL)==1, continue; end
        plot(vel_IL,rhoVelT_IL(:,kN_IL)-rhoSRdirectVel_IL, ...
            'LineWidth',1.3,'DisplayName',sprintf('N=%d',N_IL(kN_IL)));
    end
    plot([min(vel_IL) max(vel_IL)],[0 0],'k--','DisplayName','SR reference');
    grid on; xlabel('Longitudinal velocity (m/s)'); ylabel('Difference in equivalent spectral radius');
    legend('Location','best');
    % Guardado opcional de resultados (descomentar si interesa):
    % save('barrido_velocidades_IL.mat','vel_IL','N_IL','rhoVel_IL', ...
    %     'rhoVelT_IL','rhoSRdirectVel_IL','tablaVel_IL','tabla_IL','resultados_IL');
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

function [F,Phi,errMax] = il_lift(Pd,A,B,C,D,slow,N,fases)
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
            y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,slow,fast,N,activos);
            errMax=max(errMax,norm(M*x-y,inf)/max(1,norm(y,inf)));
        end
    end
end
if nargout>2
    % Comprobar tambien un metaperiodo completo con la recurrencia directa.
    x=sin((1:nx)'); y=x;
    for j=1:N
        y=il_direct_step(y,Ap,Bp,Cp,A,B,C,D,slow,fast,N,find(fases==j));
    end
    errMax=max(errMax,norm(Phi*x-y,inf)/max(1,norm(y,inf)));
    assert(errMax<1e-9,'Falla la validacion del modelo lifted.');
end
end

function y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,slow,fast,N,activos)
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
