function [newring,newringrad] = atfastring(ring0,varargin)
%ATFASTRING Generate simplified AT structures
%
% The given ring structure is modified so that cavities are moved to the
% beginning and the rest of the ring is replaced by a linear 6x6 transfer
% matrix followed by a non-linear element providing tune shifts with
% amplitude and momentum.
%
%   [FASTRING,FASTRINGRAD]=ATFASTRING(RING)
%
%RING:          AT ring 6D disabled (with no active RF and no radiation)
%
%FASTRING:      ring with 6D disabled containing the ring parameters,
%               the cavities moved to the beginning, a linear 6x6 matrix,
%               and a non-linear element simulating linear chromaticities
%               and tune shift with amplitudes
%
%FASTRINGRAD:   ring with 6D enabled containing the ring parameters,
%               the cavities moved to the beginning, a linear 6x6 matrix,
%               a diffusion element, and a non-linear element simulating
%               linear chromaticities and tune shift with amplitudes
%
%   [FASTRING,FASTRINGRAD]=ATFASTRING(RING,REFPTS)
%
% The ring is split at the specified locations, and each section is
% transformed in the same way as previously described
%
%[FASTRING,FASTRINGRAD]=ATFASTRING(RING,'Plot') plots the tune shifts with amplitude
%
% See also ATDISABLE_6D

[~,ring0] = check_6d(ring0, false, 'strict', 0);

[energy, particle, nper] = atGetRingProperties(ring0, "Energy", "Particle", "Periodicity");
I_cav = findcells(ring0,'Frequency');
ring_temp = ring0;
for i = 1:length(I_cav)
    if ring_temp{I_cav(i)}.Length ~= 0
        CavElement = ring_temp{I_cav(i)};
        CavDrift = atdrift('CavDrift',CavElement.Length);
        ring_temp{I_cav(i)} = CavDrift;
        CavElement.Length = 0;
        ring_temp = atinsertelems(ring_temp,I_cav(i),0.5,CavElement);
        I_cav(i+1:end) = I_cav(i+1:end)+2;
    end
end
ring0 = ring_temp;

[doplot,varargs]=getflag(varargin,'Plot');
split=getargs(varargs,[]);
if islogical(split)
    iend=[find(split) length(ring0)+1];
else
    iend=[split length(ring0)+1];
end
ibeg=[1 iend(1:end-1)];

xm=0.001;
zm=0.0005;
[lindata,tunes,xsi]=atlinopt(ring0,0); %#ok<ASGLU>
gamma=(1+lindata.alpha.*lindata.alpha)./lindata.beta;

ringv=arrayfun(@rearrange,ibeg,iend,'UniformOutput',false);
ring=cat(1,ringv{:});
markers=atgetcells(ring,'FamName','xbeg|xend');
ringrad=atenable_6d(ring);

orbit4=zeros(6,sum(markers));
orbit4(1:5,:)=findsyncorbit(ring,0,markers,'strict',-1);
orbit4=num2cell(orbit4,1);
r1=detuning(ring,gamma,xm,zm,orbit4(:,1))/nper;

orbit6=num2cell(findorbit6(ringrad,markers),1);

counter=0;
wstate=warning;                               % Save the warning state
warning('Off','AT:WrongNumberOfCells');  % Disable warning
[rv,rvrad]=cellfun(@rebuild,ringv,orbit4(1:2:end),orbit6(1:2:end),...
    orbit4(2:2:end),orbit6(2:2:end),'UniformOutput',false);
warning(wstate);                              % Restore the warning state
nonlin_elem=atbaselem('NonLinear','DeltaQPass',...
    'Beta',lindata.beta,...
    'Alpha',lindata.alpha,...
    'ChromX',[xsi(1)],'ChromY',[xsi(2)],'Chrom_MaxOrder',1,...
    'Detuning',r1([1 2 4]),...
    'T1',-orbit4{end},'T2',orbit4{end});
nonlin_elemrad=atbaselem('NonLinear','DeltaQPass',...
    'Beta',lindata.beta,...
    'Alpha',lindata.alpha,...
    'ChromX',[xsi(1)],'ChromY',[xsi(2)],'Chrom_MaxOrder',1,...
    'Detuning',r1([1 2 4]),...
    'T1',-orbit6{end},'T2',orbit6{end});
newring=atSetRingProperties(cat(1,rv{:},nonlin_elem),...
    'Energy', energy, 'Particle', particle, 'Periodicity', nper);
newringrad=atSetRingProperties(cat(1,rvrad{:},nonlin_elemrad),...
    'Energy', energy, 'Particle', particle, 'Periodicity', nper);

    function rg=rearrange(i1,i2)
        slice=ring0(i1:i2-1);
        cav=atgetcells(slice,'Frequency');
        rp=atgetcells(slice,'Class','RingParam');
        mask = rp | cav;
        rg=[slice(cav);atmarker('xbeg');slice(~mask);atmarker('xend')];
    end
    function [rg,rgrad]=rebuild(slice,o4b,o6b,o4e,o6e)
        counter=counter+1;
        cc=num2str(counter);
%       m1=atmarker(['xbeg' cc]);
%       m2=atmarker(['xend' cc]);
        i1=find(atgetcells(slice,'FamName','xbeg'),1);
        dipoles=atgetcells(slice,'BendingAngle');
        theta=atgetfieldvalues(slice(dipoles),'BendingAngle');
        lendp=atgetfieldvalues(slice(dipoles),'Length');
        s=diff(findspos(slice,[1 length(slice)+1]));
        I2=sum(abs(theta.*theta./lendp));
        
        slc = atSetRingProperties(slice(i1:end), 'Energy', energy, 'Particle', particle);
        m66norad=symplectify(findm66(slc,[],o4b,'is_6d',false));
        lin_elem=atM66(['Linear_' cc],m66norad,'T1',-o4b,'T2',o4e,'Length',s,'I2',I2);
        rg=[slice(1:i1-1);lin_elem];
        
        [slicerad,radindex]=atenable_6d(slice);
        diff_elem=atQuantDiff(['Diffusion_' cc],quantumDiff(slicerad,radindex,o6b));
        slc = atSetRingProperties(slicerad(i1:end), 'Energy', energy, 'Particle', particle);
        m66rad=findm66(slc,[],o6b,'is_6d',false);
        lin_elemrad=atM66(['Linear_' cc],m66rad,'T1',-o6b,'T2',o6e,'Length',s,'I2',I2);
        rgrad=[slicerad(1:i1-1);lin_elemrad;diff_elem];
    end
    function r=detuning(ring,gamma,xm,zm,orbit)
        x2=linspace(0,xm.*xm,10);
        z2=linspace(0,zm.*zm,10);
        [nuxx,nuzx]=atnuampl(ring,sqrt(x2),1,orbit);
        [nuxz,nuzz]=atnuampl(ring,sqrt(z2),3,orbit);
        if doplot
            tune0=floor([nuxx(1);nuzz(1)]);
            subplot(2,1,1);
            plot(x2,[nuxx;nuzx]-tune0(:,ones(1,10)));
            subplot(2,1,2);
            plot(z2,[nuxz;nuzz]-tune0(:,ones(1,10)));
        end
        rx=([nuxx-nuxx(1);nuzx-nuzx(1)]*x2')./(x2([1 1],:)*x2')/gamma(1);
        rz=([nuxz-nuxz(1);nuzz-nuzz(1)]*z2')./(z2([1 1],:)*z2')/gamma(2);
        r=2*[rx;rz];
    end
end
