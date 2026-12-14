%% MARGENES DE ESTABILIDAD: I2O2, vehiculo, Applied Sciences
% Continuacion de sensibilidad_lifting.m y estabilidad_cuatro_criterios.m.
% Metodo de BUCK_margenes_N3.m (IEEE Access): ganancia comun y retardo
% fisico adicional de actuacion, estudiados SEPARADAMENTE.
% No se usa Pade, margen de fase escalar para IL, armonicos ni QFT.
% No se alteran las variables de los estudios anteriores.
% Control System Toolbox y Robust Control Toolbox (usubs).

%% 1. Opciones
vel_ME = 4:0.4:20;          % 41 plantas; usar 4:0.2:20 para 81
 gup_ME = 10.^linspace(0,3,601);       % 1 ... 1000
 gdown_ME = [10.^linspace(0,-6,601),0];% 1 ... 0
qgrid_ME = unique([0:0.25:5,6:1:200]); % tau/T; hasta 2 s para T=.01
 tolB_ME = 1e-8;             % tolerancia de biseccion en g o tau/T
 tolVal_ME = 1e-8;           % tolerancia de validacion numerica
figuras_ME = true;
exportar_ME = false;

req_ME={'Pd_IL','Kd_IL','Am_IL','Bm_IL','Cm_IL','Dm_IL','Ts_IL', ...
 'Punc','resultados_IL','tablaCriterios_IL','vel_IL','rhoVel_IL'};
for k_ME=1:numel(req_ME)
    assert(exist(req_ME{k_ME},'var')==1,'Falta %s. Ejecutar scripts previos.',req_ME{k_ME});
end
[tablaMargenesNom_ME,tablaMargenesPeor_ME,tablaMargenesMalla_ME, ...
 tablaClasicosSR_ME,validacion_ME,datos_ME] = me_run(Pd_IL,Kd_IL, ...
 Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL,Punc,resultados_IL,tablaCriterios_IL, ...
 vel_ME,vel_IL,rhoVel_IL,gup_ME,gdown_ME,qgrid_ME,tolB_ME,tolVal_ME);
fprintf('\n--- MARGENES: PLANTA NOMINAL ---\n');disp(tablaMargenesNom_ME);
fprintf('\n--- PEORES MARGENES EN LA MALLA ---\n');disp(tablaMargenesPeor_ME);
fprintf('\n--- SR: MARGENES CLASICOS NOMINALES ---\n');disp(tablaClasicosSR_ME);
fprintf('\n--- VALIDACIONES ---\n');disp(validacion_ME);
fprintf(['Sin cruce: solo limite explorado, no margen infinito. ', ...
 'Los margenes son primeras fronteras DETECTADAS en las mallas.\n']);
if figuras_ME,me_plot(tablaMargenesPeor_ME,datos_ME);end
if exportar_ME
    writetable(tablaMargenesNom_ME,'margenes_nominal.csv');
    writetable(tablaMargenesPeor_ME,'margenes_peor_caso.csv');
    writetable(tablaMargenesMalla_ME,'margenes_malla.csv');
    writetable(tablaClasicosSR_ME,'margenes_SR_clasicos.csv');
    writetable(validacion_ME,'margenes_validacion.csv');
    save('margenes_estabilidad_resultados.mat','tablaMargenesNom_ME', ...
     'tablaMargenesPeor_ME','tablaMargenesMalla_ME','tablaClasicosSR_ME', ...
     'validacion_ME','datos_ME','vel_ME','gup_ME','gdown_ME','qgrid_ME','Ts_IL');
end

%% 2. Analisis principal
function [Nom,Worst,All,Class,V,Data]=me_run(Pnom,Kd,A,B,C,D,T,Punc,rr,tc, ...
 vel,velOld,rhoOld,gup,gdown,qgrid,tb,tv)
assert(issiso(Pnom)&&issiso(Kd)&&abs(Pnom.Ts-T)<1e-12&&abs(Kd.Ts-T)<1e-12);
assert(norm(D,inf)<1e-12&&abs(Kd.D)<1e-12,'Se espera D=0.');
assert(numel(rr)==height(tc)&&size(rhoOld,2)==height(tc));
assert(all(isfinite(vel))&&all(vel>=4 & vel<=20));
assert(gup(1)==1&&all(diff(gup)>0)&&gdown(1)==1&&all(diff(gdown)<0)&&gdown(end)==0);
assert(qgrid(1)==0&&all(diff(qgrid)>0)&&numel(qgrid)>1);
vel=unique([vel(:);10]);nv=numel(vel);nc=height(tc);inom=find(vel==10,1);
sr=find(strcmp(tc.Criterio,'SR'));assert(isscalar(sr)&&tc.N(sr)==1);
ns=unique(tc.N(:)).';
ks=cell(nc,1);errF=0;errBaseline=0;errOld=0;numOld=0;errSR=0;
errCross=0;errDelay=0;errBoundary=0;numCross=0;
for ic=1:nc
    assert(rr(ic).N==tc.N(ic)&&strcmp(rr(ic).criterio,tc.Criterio{ic}));
    ks{ic}=me_controller(A,B,C,D,rr(ic).slowGroups,rr(ic).N,T);
    [F,Phi]=me_closed_phases(Pnom,A,B,C,D,rr(ic).slowGroups,rr(ic).N);
    errF=max(errF,me_rel(Phi,rr(ic).Phi));
    for j=1:rr(ic).N,errF=max(errF,me_rel(F{j},rr(ic).F{j}));end
end
% Las fronteras se guardan en unidades g y q=tau/T. Cuando no hay
% cruce, se guarda el extremo explorado con bandera Found=false.
rho0=nan(nv,nc);gu=rho0;gl=rho0;qd=rho0;
fu=false(nv,nc);fl=fu;fd=fu;
% Curvas nominales: se dejan NaN los puntos posteriores al primer cruce
% (excepto el primer punto inestable, que se conserva).
Rup=nan(numel(gup),nc);Rdown=nan(numel(gdown),nc);Rdelay=nan(numel(qgrid),nc);
[Ak,Bk,Ck,Dk]=ssdata(Kd);assert(abs(Dk)<1e-12);
classRaw=allmargin(Pnom*Kd);
CG=classRaw.GainMargin(:);CP=classRaw.PhaseMargin(:);CD=classRaw.DelayMargin(:);
cgu=CG(isfinite(CG)&CG>1);cgl=CG(isfinite(CG)&CG>=0&CG<1);
cdq=CD(isfinite(CD)&CD>=0);cpm=CP(isfinite(CP));
if isempty(cgu),classUp=NaN;else,classUp=min(cgu);end
if isempty(cgl),classLo=NaN;else,classLo=max(cgl);end
if isempty(cdq),classDelay=NaN;else,classDelay=min(cdq);end
if isempty(cpm),classPM=NaN;else,[~,ix]=min(abs(cpm));classPM=cpm(ix);end
for iv=1:nv
    vx=vel(iv);
    fprintf('Vx=%g (%d/%d): iniciando exploracion de ganancia.\n',vx,iv,nv);
    P=ss(usubs(Punc,'vx',vx));[Ac,Bc,Cc,Dc]=ssdata(P);
    assert(abs(Dc)<1e-12,'La planta debe ser estrictamente propia.');
    Pd=c2d(P,T,'zoh');[Ad,Bd,Cp,Dp]=ssdata(Pd);assert(abs(Dp)<1e-12);
    % c2d ZOH conserva las coordenadas del ss continuo; comprobarlo.
    [At,Bt]=me_zoh_cont(Ac,Bc,T);
    errDelay=max([errDelay,me_rel(Ad,At),me_rel(Bd,Bt),me_rel(Cp,Cc)]);
    assert(errDelay<tv,'No coinciden coordenadas ZOH.');
    Ph=cell(max(ns),1);for n=ns,Ph{n}=me_lti(Pd,n);end
    % Validacion del retardo exacto por una integracion en dos tramos.
    for q=[0 .37 1 1.63 3]
        errDelay=max(errDelay,me_validate_delay(Ac,Bc,Cc,Ad,Bd,T,q));
    end
    for ic=1:nc
        n=tc.N(ic);H=Ph{n};K=ks{ic};
        rho0(iv,ic)=me_rho(H,K,1);
        assert(rho0(iv,ic)<1,'Base inestable: vx=%g ID=%d.',vx,tc.ID(ic));
        [~,Phi]=me_closed_phases(Pd,A,B,C,D,rr(ic).slowGroups,n);
        errBaseline=max(errBaseline,abs(rho0(iv,ic)-max(abs(eig(Phi)))));
        io=find(abs(velOld(:)-vx)<1e-9,1);
        if ~isempty(io),errOld=max(errOld,abs(rho0(iv,ic)-rhoOld(io,ic)));numOld=numOld+1;end
        if ic==sr
            Fsr=[Ad-Bd*Dk*Cp Bd*Ck;-Bk*Cp Ak];
            errSR=max(errSR,abs(rho0(iv,ic)-max(abs(eig(Fsr)))));
        end
        fg=@(g)me_rho(H,K,g);
        [gu(iv,ic),fu(iv,ic),ru,eb]=me_boundary(fg,gup,tb);
        errBoundary=max(errBoundary,eb);
        [gl(iv,ic),fl(iv,ic),rl,eb]=me_boundary(fg,gdown,tb);
        errBoundary=max(errBoundary,eb);
        if iv==inom,Rup(:,ic)=ru;Rdown(:,ic)=rl;end
        % Validacion independiente del multiplicador comun, no solo g=1.
        if iv==inom
            for g=[.25 1 2]
                Pgain=ss(Ad,g*Bd,Cp,0,T);
                [~,Phi]=me_closed_phases(Pgain,A,B,C,D,rr(ic).slowGroups,n);
                errCross=max(errCross,abs(fg(g)-max(abs(eig(Phi)))));numCross=numCross+1;
            end
        end
    end
    % Barrido del retardo compartiendo planta lifted para los 4 criterios.
    % No se vuelve a explorar una configuracion tras detectar su primer cruce.
    fprintf('Vx=%g (%d/%d): iniciando exploracion de retardo.\n',vx,iv,nv);
    prev=rho0(iv,:);rd=nan(numel(qgrid),nc);rd(1,:)=prev;
    for iq=2:numel(qgrid)
        q=qgrid(iq);active=find(~fd(iv,:));if isempty(active),break;end
        if mod(iq,25)==0
            fprintf('  Retardo = %.1f ms; %d configuraciones sin cruce detectado.\n',1000*T*q,numel(active));
        end
        Pdq=me_delayed(Ac,Bc,Cc,Ad,Bd,T,q);
        Hq=cell(max(ns),1);
        for n=unique(tc.N(active)).',Hq{n}=me_lti(Pdq,n);end
        for ic=active(:).'
            n=tc.N(ic);K=ks{ic};rho=me_rho(Hq{n},K,1);rd(iq,ic)=rho;
            if rho>=1
                fq=@(qq)me_rho(me_lti(me_delayed(Ac,Bc,Cc,Ad,Bd,T,qq),n),K,1);
                [qd(iv,ic),fd(iv,ic),eb]=me_bisect(fq,qgrid(iq-1),q,prev(ic),rho,tb);
                errBoundary=max(errBoundary,eb);
            else
                prev(ic)=rho;
            end
        end
    end
    qd(iv,~fd(iv,:))=qgrid(end);
    if iv==inom
        Rdelay=rd;
        % Validacion del lifting del retardo con fases en lazo cerrado.
        % Usar retardos fraccionarios y enteros, y la frontera detectada.
        for ic=1:nc
            n=tc.N(ic);K=ks{ic};qtest=[.37 1 1.63];
            if fd(iv,ic),qtest=[qtest qd(iv,ic)];end
            for q=qtest
                Pq=me_delayed(Ac,Bc,Cc,Ad,Bd,T,q);
                [~,Phi]=me_closed_phases(Pq,A,B,C,D,rr(ic).slowGroups,n);
                errCross=max(errCross,abs(me_rho(me_lti(Pq,n),K,1)-max(abs(eig(Phi)))));
                numCross=numCross+1;
            end
        end
    end
    fprintf('Vx=%g (%d/%d): cruces ganancia superior %d/%d; inferior %d/%d; retardo %d/%d.\n', ...
        vx,iv,nv,nnz(fu(iv,:)),nc,nnz(fl(iv,:)),nc,nnz(fd(iv,:)),nc);
end
assert(max([errF,errBaseline,errOld,errSR,errCross,errDelay])<tv, ...
 'Falla una validacion del modelo (error max=%g).',max([errF,errBaseline,errOld,errSR,errCross,errDelay]));
% Error de la ecuacion rho=1 en los puntos medios finales. La tolerancia
% de biseccion se refiere al parametro, no a rho; se informa por separado.
base=tc(:,{'ID','Criterio','N','nMedio'});
All=base(repelem((1:nc)',nv),:);All.Vx=repmat(vel,nc,1);
All.rho0=rho0(:);All.GainUpper=gu(:);All.GainUpper_dB=20*log10(gu(:));All.FoundUpper=fu(:);
% Si no hay frontera inferior no se informa -Inf como margen certificado.
lo=gl;lo(~fl)=NaN;All.GainLower=lo(:);All.GainLower_dB=20*log10(lo(:));All.FoundLower=fl(:);
All.Delay_T=qd(:);All.Delay_s=T*qd(:);All.Delay_ms=1000*T*qd(:);All.FoundDelay=fd(:);
Nom=All(All.Vx==vel(inom),:);
Worst=base;
[wu,iu]=min(gu,[],1);[wd,id]=min(qd,[],1);
Worst.GainUpperMin=wu(:);Worst.GainUpperMin_dB=20*log10(wu(:));Worst.VxUpper=vel(iu(:));
Worst.FoundUpper=false(nc,1);Worst.NumUpperFound=sum(fu,1).';
Worst.GainLowerMax=nan(nc,1);Worst.GainLowerMax_dB=nan(nc,1);Worst.VxLower=nan(nc,1);
Worst.FoundLower=any(fl,1).';Worst.NumLowerFound=sum(fl,1).';
Worst.DelayMin_T=wd(:);Worst.DelayMin_s=T*wd(:);Worst.DelayMin_ms=1000*T*wd(:);
Worst.VxDelay=vel(id(:));Worst.FoundDelay=false(nc,1);Worst.NumDelayFound=sum(fd,1).';
for ic=1:nc
    % En caso de empate en el extremo de exploracion, preferir una frontera
    % detectada frente a un caso censurado. Un minimo censurado es solo cota explorada.
    hit=find(fu(:,ic)&gu(:,ic)==wu(ic),1);
    if ~isempty(hit),Worst.FoundUpper(ic)=true;Worst.VxUpper(ic)=vel(hit);end
    hit=find(fd(:,ic)&qd(:,ic)==wd(ic),1);
    if ~isempty(hit),Worst.FoundDelay(ic)=true;Worst.VxDelay(ic)=vel(hit);end
    ii=find(fl(:,ic));
    if ~isempty(ii)
        [v,j]=max(gl(ii,ic));Worst.GainLowerMax(ic)=v;Worst.GainLowerMax_dB(ic)=20*log10(v);Worst.VxLower(ic)=vel(ii(j));
    end
end
Worst.rho0Max=max(rho0,[],1).';Worst.EstableBase=all(rho0<1,1).';
% allmargin: en discreto DelayMargin se expresa en MULTIPLOS de Ts.
% Margen clasico de fase/retardo ideal discreto: solo SR; no es el
% mismo modelo fisico fraccionario ZOH, por lo que no se exige igualdad.
classGainErr=NaN;
if fu(inom,sr)&&isfinite(classUp),classGainErr=abs(gu(inom,sr)-classUp)/max(1,classUp);end
Class=table(classUp,20*log10(classUp),classLo,20*log10(classLo),classPM, ...
 classDelay,T*classDelay,1000*T*classDelay,gu(inom,sr),fu(inom,sr), ...
 qd(inom,sr),T*qd(inom,sr),1000*T*qd(inom,sr),fd(inom,sr),classGainErr, ...
 'VariableNames',{'GMupperClassic','GMupperClassic_dB','GMlowerClassic','GMlowerClassic_dB', ...
 'PMClassic_deg','DelayClassic_T','DelayClassic_s','DelayClassic_ms','GainUpperNumerical', ...
 'FoundUpper','DelayPhysical_T','DelayPhysical_s','DelayPhysical_ms','FoundDelay','ErrorRelGainClassic'});
if isfinite(classGainErr)&&classGainErr>1e-4
    warning('El margen superior SR no coincide con allmargin: revisar cruces/malla.');
end
V=table(nv,nc,nv*nc,numOld,numCross,errF,errBaseline,errOld,errSR,errCross,errDelay,errBoundary,classGainErr, ...
 'VariableNames',{'NumVel','NumConfig','NumCasos','NumRegresionRho','NumCrucesValidados', ...
 'ErrorF_PhiNominal','ErrorLazoAbiertoCerradoBase','ErrorRhoPrevio','ErrorSR','ErrorRhoGananciaRetardo', ...
 'ErrorDiscretizacionRetardo','MaxResiduoRhoFrontera','ErrorRelGainClassic'});
Data=struct('vel',vel,'T',T,'base',base,'sr',sr,'inom',inom,'gup',gup,'gdown',gdown, ...
 'qgrid',qgrid,'rho0',rho0,'gu',gu,'gl',gl,'qd',qd,'fu',fu,'fl',fl,'fd',fd, ...
 'Rup',Rup,'Rdown',Rdown,'Rdelay',Rdelay,'ClassicalRaw',classRaw);
end

%% 3. Busqueda y biseccion (primera frontera detectada)
function [crit,found,r,eb]=me_boundary(f,grid,tol)
r=nan(numel(grid),1);r(1)=f(grid(1));assert(r(1)<1);
crit=grid(end);found=false;eb=0;
for j=2:numel(grid)
    r(j)=f(grid(j));
    if r(j)>=1
        [crit,found,eb]=me_bisect(f,grid(j-1),grid(j),r(j-1),r(j),tol);return
    end
end
end
function [crit,found,eb]=me_bisect(f,a,b,ra,rb,tol)
% a es estable, b inestable; no presupone que a<b (ganancia inferior).
assert(ra<1&&rb>=1);found=true;
for it=1:100
    c=(a+b)/2;rc=f(c);
    if rc<1,a=c;else,b=c;end
    if abs(b-a)<=tol*max(1,abs(c)),break;end
end
crit=(a+b)/2;eb=abs(f(crit)-1);
end

%% 4. Planta con retardo fisico exacto del actuador ZOH
function P=me_delayed(Ac,Bc,Cc,Ad,Bd,T,q)
assert(isfinite(q)&&q>=0);
% tau=m*T+f. En [kT,kT+f): u[k-m-1]; luego u[k-m].
m=floor(q+1e-12);f=max(0,(q-m)*T);
if f<1e-12*T,f=0;end
nx=size(Ad,1);
if f==0,Blate=Bd;Bearly=zeros(nx,1);nh=m;
else,[~,Blate]=me_zoh_cont(Ac,Bc,T-f);Bearly=Bd-Blate;nh=m+1;end
A=zeros(nx+nh);B=zeros(nx+nh,1);A(1:nx,1:nx)=Ad;
if m==0,B(1:nx)=Blate;else,A(1:nx,nx+m)=Blate;end
if f>0,A(1:nx,nx+m+1)=Bearly;end
if nh>0
    B(nx+1)=1;
    if nh>1,A(nx+2:end,nx+1:end-1)=eye(nh-1);end
end
P=ss(A,B,[Cc zeros(1,nh)],0,T);
end
function [A,B]=me_zoh_cont(Ac,Bc,h)
n=size(Ac,1);E=expm([Ac Bc;zeros(1,n+1)]*h);A=E(1:n,1:n);B=E(1:n,end);
end
function err=me_validate_delay(Ac,Bc,Cc,Ad,Bd,T,q)
% Entrada determinista y estados no nulos, comparar con dos exponentiales.
P=me_delayed(Ac,Bc,Cc,Ad,Bd,T,q);[A,B,C,D]=ssdata(P);
n=size(Ad,1);nh=size(A,1)-n;m=floor(q+1e-12);f=max(0,(q-m)*T);
if f<1e-12*T,f=0;end
x=sin((1:n)');h=cos((1:nh)');u=.37;
if m==0,ul=u;else,ul=h(m);end
if f==0,ue=0;else,ue=h(m+1);end
[A1,B1]=me_zoh_cont(Ac,Bc,f);[A2,B2]=me_zoh_cont(Ac,Bc,T-f);
xnext=A2*(A1*x+B1*ue)+B2*ul;
if nh>0,hnext=[u;h(1:end-1)];else,hnext=zeros(0,1);end
err=max(me_rel(A*[x;h]+B*u,[xnext;hnext]),abs(C*[x;h]+D*u-Cc*x));
end

%% 5. Lifting abierto: mismas convenciones de sensibilidad_lifting.m
function G=me_lti(F,n)
[A,B,C,D]=ssdata(ss(F));nx=size(A,1);assert(issiso(F));
% Potencias con producto por A dispersa (historia del retardo); evita
% multiplicaciones densas cubicas innecesarias para grandes retardos.
As=sparse(A);AA=eye(nx);BB=zeros(nx,n);CC=zeros(n,nx);DD=zeros(n);
for j=1:n
    BB(:,j)=AA*B;CC(j,:)=C*AA;DD(j,j)=D;
    for k=1:j-1,DD(j,k)=CC(j-k,:)*B;end
    AA=As*AA;
end
BB=BB(:,end:-1:1);
% ss requiere matrices densas; conservar el producto disperso anterior.
G=ss(full(AA),full(BB),full(CC),full(DD),n*F.Ts);
end
function K=me_controller(A,B,C,D,groups,n,T)
ng=numel(groups);assert((ng==0&&n==1)||ng==n);
fast=setdiff(1:size(A,1),[groups{:}],'stable');
K=me_lti(ss(A(fast,fast),B(fast),C(fast),D,T),n);
for j=1:ng
    ii=groups{j};m=numel(ii);[An,Bn]=me_zoh(A(ii,ii),B(ii),n);
    Aa=[An,zeros(m,1);C(ii),0];Ba=zeros(m+1,n);Ba(1:m,j)=Bn;
    Ca=zeros(n,m+1);Ca(1:j-1,end)=1;Ca(j:end,1:m)=repmat(C(ii),n-j+1,1);
    K=K+ss(Aa,Ba,Ca,zeros(n),n*T);
end
end
function [An,Bn]=me_zoh(A,B,n)
An=eye(size(A));Bn=zeros(size(B));for j=1:n,An=A*An;Bn=A*Bn+B;end
end
function rho=me_rho(P,K,g)
% Lazo cerrado COMPLETO sin minreal; incluye memorias y estados de retardo.
[Ap,Bp,Cp,Dp]=ssdata(P);[Ak,Bk,Ck,Dk]=ssdata(K);np=size(Ap,1);n=size(Dp,1);
E=-(eye(n)+g*Dp*Dk)\[Cp g*Dp*Ck];
U=g*([zeros(n,np) Ck]+Dk*E);
Acl=blkdiag(Ap,Ak)+[Bp*U;Bk*E];
rho=max(abs(eig(Acl)));assert(isfinite(rho),'Radio espectral no finito.');
end

%% 6. Validacion independiente: matrices de fase del lifting cerrado
function [F,Phi]=me_closed_phases(Pd,A,B,C,D,groups,n)
[Ap,Bp,Cp,Dp]=ssdata(Pd);assert(norm(Dp,inf)<1e-12);
np=size(Ap,1);nc=size(A,1);ng=numel(groups);nx=np+nc+ng;
assert((ng==0&&n==1)||ng==n);
ip=1:np;ic=np+(1:nc);ih=np+nc+(1:ng);
fast=setdiff(1:nc,[groups{:}],'stable');E=zeros(1,nx);E(ip)=-Cp;
F=cell(1,n);Phi=eye(nx);
for j=1:n
    U=D*E;U(ic(fast))=U(ic(fast))+C(fast);U(ih)=1;
    if ng>0,ii=groups{j};U(ih(j))=0;U(ic(ii))=U(ic(ii))+C(ii);end
    M=eye(nx);M(ip,:)=Bp*U;M(ip,ip)=M(ip,ip)+Ap;
    M(ic(fast),:)=B(fast)*E;M(ic(fast),ic(fast))=M(ic(fast),ic(fast))+A(fast,fast);
    if ng>0
        [An,Bn]=me_zoh(A(ii,ii),B(ii),n);
        M(ic(ii),:)=Bn*E;M(ic(ii),ic(ii))=M(ic(ii),ic(ii))+An;
        M(ih(j),:)=0;M(ih(j),ic(ii))=C(ii);
    end
    F{j}=M;Phi=M*Phi;
end
end
function e=me_rel(a,b)
e=norm(a-b,inf)/max([1,norm(a,inf),norm(b,inf)]);
end

%% 7. Figuras: margenes peor caso y ejemplos nominales
function me_plot(W,D)
criteria={'Modal speed','Static gain','CB coupling','Hankel HSV'};colors=lines(4);
figure('Name','Worst detected margins','Color','w');
subplot(1,2,1);hold on;grid on;
for j=1:4
    ii=find(strcmp(W.Criterio,criteria{j}));[nn,k]=sort(W.N(ii));ii=ii(k);
    plot(nn,W.GainUpperMin_dB(ii),'o-','Color',colors(j,:),'DisplayName',criteria{j});
    z=~W.FoundUpper(ii);plot(nn(z),W.GainUpperMin_dB(ii(z)),'^','Color',colors(j,:),'HandleVisibility','off');
end
yline(W.GainUpperMin_dB(D.sr),'k--','DisplayName','SR');xlabel('Interlacing factor N');ylabel('Upper gain margin (dB)');legend('Location','best');title('Minimum over velocity grid');
subplot(1,2,2);hold on;grid on;
for j=1:4
    ii=find(strcmp(W.Criterio,criteria{j}));[nn,k]=sort(W.N(ii));ii=ii(k);
    plot(nn,W.DelayMin_ms(ii),'o-','Color',colors(j,:),'DisplayName',criteria{j});
    z=~W.FoundDelay(ii);plot(nn(z),W.DelayMin_ms(ii(z)),'^','Color',colors(j,:),'HandleVisibility','off');
end
yline(W.DelayMin_ms(D.sr),'k--','DisplayName','SR');xlabel('Interlacing factor N');ylabel('Additional actuation delay (ms)');legend('Location','best');title('Minimum over velocity grid');
% Triangulos: sin cruce detectado, limite de busqueda (no infinito).
ix=[D.sr;find(strcmp(D.base.Criterio,'CB coupling')&D.base.N==7); ...
 find(strcmp(D.base.Criterio,'Hankel HSV')&D.base.N==8)];
figure('Name','Nominal stability boundaries','Color','w');
subplot(1,2,1);hold on;grid on;
for j=1:numel(ix)
    k=ix(j);n=D.base.N(k);semilogx(D.gup,D.Rup(:,k).^(1/n),'LineWidth',1.3, ...
      'DisplayName',sprintf('%s N=%d',D.base.Criterio{k},n));
end
yline(1,'k:','HandleVisibility','off');xlabel('Common gain multiplier');ylabel('Equivalent spectral radius per T');legend('Location','best');
subplot(1,2,2);hold on;grid on;
for j=1:numel(ix)
    k=ix(j);n=D.base.N(k);plot(1000*D.T*D.qgrid,D.Rdelay(:,k).^(1/n),'LineWidth',1.3, ...
       'DisplayName',sprintf('%s N=%d',D.base.Criterio{k},n));
end
yline(1,'k:','HandleVisibility','off');xlabel('Additional actuation delay (ms)');ylabel('Equivalent spectral radius per T');legend('Location','best');
end
