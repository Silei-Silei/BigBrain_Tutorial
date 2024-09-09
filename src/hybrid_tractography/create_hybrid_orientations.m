% addpath(genpath('~/Documents/MATLAB/'))
% addpath ./SupportingFunctions/

function create_hybrid_orientations(slideno,regfile,stain,half,bdpxfolder,dwiout)


    debugging = true;
    warning('off', 'all');


    if ~exist('bdpxfolder','var')
        bdpxfolder = './BigMac-Data/MRI/Postmortem/dwi/b04k/0.6mm/data.bedpostX/';
        % Note, code assumes there is a dtifit folder with FA at bdpxfolder../data.dtifit/dtifit_FA
    end

    if ~exist('dwiout','var')
        dwiout  = 'dwi_0.6mm_b4kspace';
    end

    if strcmp(stain,'PLI')
        base = ['./BigMac-Data/Microscopy/' stain '/' half '/' slideno '/'];
    else
        base = ['./BigMac-Data/Microscopy/' stain '/' half '/' slideno(1:end-1) 'x/structureTensor/' slideno '_ST_150/'];
    end

    regorig = regfile;
    loop = 1;
    while loop>0

        if exist([base '/' regorig '/Right'],'dir') && loop==1
            regfile = [regorig '/Right/'];
            loop = 2;
            sprintf('Processing right mask')
        elseif exist([base '/' regorig '/Left'],'dir') && loop==2
            regfile = [regorig '/Left/'];
            loop = 0;
            sprintf('Processing left mask')
        else
            loop = 0;
            sprintf('Processing full slide')
        end

        ddir = [base regfile '/VectorMapping/'];
        if ~exist([ddir '/HybridOrientations/' dwiout '_hybrid_orientations.mat'],'file')
            disp('Generating hybrid orientations')

            if ~exist('dyads','var')
                %% MRI
                % Load dyads(+ dispersion) output from BAS
                disp('Loading BAS data')
                mask = double(read_avw('./BigMac-Data/MRI/Postmortem/dwi/b04k/0.6mm/data/nodif_brain_mask.nii.gz'));
                mask(mask==0) = nan;

                dyads.th1 = double(read_avw([bdpxfolder '/merged_th1samples.nii.gz'])).*mask;
                dyads.th2 = double(read_avw([bdpxfolder '/merged_th2samples.nii.gz'])).*mask;
                dyads.th3 = double(read_avw([bdpxfolder '/merged_th3samples.nii.gz'])).*mask;
                dyads.phi1 = double(read_avw([bdpxfolder '/merged_ph1samples.nii.gz'])).*mask;
                dyads.phi2 = double(read_avw([bdpxfolder '/merged_ph2samples.nii.gz'])).*mask;
                dyads.phi3 = double(read_avw([bdpxfolder '/merged_ph3samples.nii.gz'])).*mask;

                % load ard masks to mask dyads which dont survive ard
                dyads.f1 = double(read_avw([bdpxfolder '/merged_f1samples.nii.gz'])).*mask;
                dyads.mean = double(read_avw([bdpxfolder '/mean_f1samples.nii.gz'])).*mask;
                dyads.f2 = double(read_avw([bdpxfolder '/merged_f2samples.nii.gz'])).*mask;
                dyads.f3 = double(read_avw([bdpxfolder '/merged_f3samples.nii.gz'])).*mask;
                thresh = 0.05;
                dyads.r1 =dyads.f1; dyads.r2=dyads.f2; dyads.r3=dyads.f3;

                dyads.r1(dyads.f1<thresh) = nan; 
                dyads.r2(dyads.f2<thresh) = nan; 
                dyads.r3(dyads.f3<thresh) = nan; 

                dyads.f1(dyads.f1<thresh) = nan; dyads.f1(dyads.f1>=thresh) = 1;
                dyads.f2(dyads.f2<thresh) = nan; dyads.f2(dyads.f2>=thresh) = 1;
                dyads.f3(dyads.f3<thresh) = nan; dyads.f3(dyads.f3>=thresh) = 1;
                

            end
            disp('running main')
            main(ddir,dwiout,dyads,mask,debugging);
        end

        % Combine orientations over MRI voxels and fit spherical harmonics
        % Output at three different spatial resolutions, 0.4mm, 0.6mm and 1mm isotropic

        maskfile = './BigMac-Data/MRI/Postmortem/dwi/b04k/0.6mm/data/nodif_brain_mask.nii.gz';
        
        if ~exist([ddir '/HybridOrientations/TopLeftCorner/res1mmX1mm/' dwiout '_SH_fsl.nii.gz'],'file')
            disp('Reconstructing ODFs at 1mm')
            hybrid_nifti_SH(ddir,maskfile,1.0,1.0,bdpxfolder,dwiout,debugging,false);
        end


        %if ~exist([ddir '/HybridOrientations/TopLeftCorner/res0.6mmX0.6mm/' dwiout '_SH_fsl.nii.gz'],'file')
        %    disp('Reconstructing ODFs at 0.6mm')
        %    hybrid_nifti_SH(ddir,maskfile,0.6,0.6,bdpxfolder,dwiout,debugging,false);
        %end
    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function main(ddir,dwiout,dyads,mask,debugging)

    finplane = [dwiout  '_inplane'];
    fnorm = [dwiout '_norm'];
    fcoords = [dwiout '_coords'];

    if ~debugging
        outbase = [ddir '/HybridOrientations/'];
    else
        outbase = [ddir '/HybridOrientations/TopLeftCorner/'];
    end

    if ~exist(outbase,'dir')
        mkdir(outbase);
    end

    if exist([outbase dwiout '_micro.mat'],'file')
        micro = load([outbase dwiout '_micro.mat']);
        [micro.hr1,micro.hr2,~] = size(micro.inplane);
    else
        micro.inplane = load_vector([ddir finplane]);
        micro.norm = load_vector([ddir fnorm]);

        [micro.hr1,micro.hr2,~] = size(micro.inplane);
        micro.coords = load_coords([ddir fcoords],mask);

        if debugging, save([outbase dwiout '_micro.mat'],'micro'), end
    end


    % Remove (=nan) all micro.coords which do not fit in the tissue mask
    tmp = reshape(micro.coords,[],3);
    ind = tmp(:,1)<1|tmp(:,2)<1|tmp(:,3)<1; % ignore coords which fall outside imaging volume
    ind = nonzeros(ind);
    tmp(ind,:) = nan;


    tmp(isnan(mask(i)),:) = nan;
    tmp = reshape(tmp,size(micro.coords));

    micro.coords = tmp;
    
    clear tmp


    if debugging
        %% extract ROI for testing
        % Top left hand corner
        %r1 = 1:ceil(micro.hr1/4);
        %r2 = 1:ceil(micro.hr2/4);
        r1 = micro.hr1;
        r2 = micro.hr2;

        micro.inplane = micro.inplane(r1,r2,:);
        micro.norm = micro.norm(r1,r2,:);
        micro.coords = micro.coords(r1,r2,:);
        
        tmp = micro.coords(:);
        tmp = tmp(~isnan(tmp));
        maxValue = max(tmp)
    end


    %% PROJECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % compare micro inplane with BAS samples projected onto the microscopy plane
    % output BAS orientation closest to the micro pixel
    % i.e. correct the inclination
    if exist([outbase dwiout '_projected.mat'],'file')
        load([outbase dwiout '_projected.mat'])
    else
        projected = compare_projections(micro,dyads,1*10^4);
        projected.pop = ceil(projected.ind./size(dyads.th1,4));
        disp('compare projection done')


    end

    %% If a2 is more than pi/2 away from inplane, must negate direction
    clear tmp
    tmp.inplane = reshape(micro.inplane,[],3);
    tmp.a1 = reshape(projected.a1,[],3);
    tmp.a2 = reshape(projected.a2,[],3);
    cosang = sum(tmp.inplane.*tmp.a2,2);

    tmp.a1(cosang<0,:) = -tmp.a1(cosang<0,:);
    tmp.a2(cosang<0,:) = -tmp.a2(cosang<0,:);

    %% Calulate a2 norm - more fair visual comparison with micro.inplane
    tmp.a2norm = tmp.a2./sqrt(sum(tmp.a2 .^ 2, 2));


    projected.a1 = reshape(tmp.a1,size(projected.a1));
    projected.a2 = reshape(tmp.a2,size(projected.a2));
    projected.a2norm = reshape(tmp.a2norm,size(projected.a2));

    imwrite((squeeze(projected.a1(:,:,1))+1)/2,[outbase dwiout '_projected_a1_x.tif']);
    imwrite((squeeze(projected.a1(:,:,2))+1)/2,[outbase dwiout '_projected_a1_y.tif']);
    imwrite((squeeze(projected.a1(:,:,3))+1)/2,[outbase dwiout '_projected_a1_z.tif']);

    imwrite((squeeze(projected.a2(:,:,1))+1)/2,[outbase dwiout '_projected_a2_x.tif']);
    imwrite((squeeze(projected.a2(:,:,2))+1)/2,[outbase dwiout '_projected_a2_y.tif']);
    imwrite((squeeze(projected.a2(:,:,3))+1)/2,[outbase dwiout '_projected_a2_z.tif']);

    imwrite((squeeze(projected.a2norm(:,:,1))+1)/2,[outbase dwiout '_projected_a2norm_x.tif']);
    imwrite((squeeze(projected.a2norm(:,:,2))+1)/2,[outbase dwiout '_projected_a2norm_y.tif']);
    imwrite((squeeze(projected.a2norm(:,:,3))+1)/2,[outbase dwiout '_projected_a2norm_z.tif']);


    %% Reconstruct the micro orientation in 3D
    % Resize inplane angle to have same magnitude as a2
    % add a1 to inplane angle

    micro.vect3D = tmp.inplane.*sqrt(sum(tmp.a2 .^ 2, 2))+tmp.a1;
    micro.vect3D = reshape(micro.vect3D,size(micro.inplane));



    fields = {'inplane','norm','hr1','hr2'};
    micro = rmfield(micro,fields);
    projected = rmfield(projected,'a2norm');
    save([outbase dwiout '_hybrid_orientations.mat'],'projected','micro')

    disp('Processing complete')


end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function out = compare_projections(micro,dyads,batchsize)

    disp('compare projections start')
    micro.coords = floor(micro.coords);
    [s1,s2,~] = size(micro.inplane);

    out.a1 = nan(s1*s2,3);
    out.a2 = nan(s1*s2,3);
    out.ang = nan(s1*s2,1);
    out.ind = nan(s1*s2,1);

    % Vectorise
    % Process image in batches as to not get memory issues
    % For a given batch of micro pixels, find dwi dyads
    % Calc angle between micropixel (pos and neg) and all three dyads - checking
    % dyads survive ard
    % Take minimum angle

    tmpcoords = reshape(micro.coords,[],3);
    tmpinplane = reshape(micro.inplane,[],3);
    tmpnorm = reshape(micro.norm,[],3);

    % Only process pixels inside tissue mask
    removed = isnan(tmpcoords(:,1));
    tmpcoords(removed,:) = [];
    tmpnorm(removed,:) = [];
    tmpinplane(removed,:) = [];

    a1 = nan(size(tmpcoords));
    a2 = nan(size(tmpcoords));
    ang = nan(size(tmpcoords,1),1);
    ind = nan(size(tmpcoords,1),1);


    % linearise dyads
    dyads.s = size(dyads.th1);

    dyads.th1 = reshape(dyads.th1,[],dyads.s(4));
    dyads.th2 = reshape(dyads.th2,[],dyads.s(4));
    dyads.th3 = reshape(dyads.th3,[],dyads.s(4));

    dyads.phi1 = reshape(dyads.phi1,[],dyads.s(4));
    dyads.phi2 = reshape(dyads.phi2,[],dyads.s(4));
    dyads.phi3 = reshape(dyads.phi3,[],dyads.s(4));

    dyads.f1 = reshape(dyads.f1,[],dyads.s(4));
    dyads.f2 = reshape(dyads.f2,[],dyads.s(4));
    dyads.f3 = reshape(dyads.f3,[],dyads.s(4));

    dyads.r1 = reshape(dyads.r1,[],dyads.s(4));
    dyads.r2 = reshape(dyads.r2,[],dyads.s(4));
    dyads.r3 = reshape(dyads.r3,[],dyads.s(4));

    for start = 1:batchsize:size(tmpcoords,1)
        %stop = min([start+batchsize-1,size(tmpcoords,1)]);
        stop = min(start+batchsize-1,size(tmpcoords,1));
        i = tmpcoords(start:stop,1);
        j = tmpcoords(start:stop,2);
        k = tmpcoords(start:stop,3);

        indd = sub2ind(size(dyads.mean),i,j,k);

        selected = dyadprojection(tmpinplane(start:stop,:),tmpnorm(start:stop,:),...
            dyads,indd);

        a1(start:stop,:) = selected.a1;
        a2(start:stop,:) = selected.a2;
        ang(start:stop) = selected.ang;
        ind(start:stop) = selected.ind;


    end

    out.a1(~removed,:) = a1;
    out.a2(~removed,:) = a2;
    out.ang(~removed) = ang;
    out.ind(~removed) = ind;

    % reshape outputs
    out.ang = reshape(out.ang,s1,s2);
    out.ind = reshape(out.ind,s1,s2);
    out.a1 = reshape(out.a1,s1,s2,3);
    out.a2 = reshape(out.a2,s1,s2,3);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function selected = dyadprojection(microvect,micronorm,dyads,ind)

    % Concatenate all dyad populations together
    dyads.f2(dyads.f2==0) = nan;
    dyads.f3(dyads.f3==0) = nan;

    th = nan(numel(ind),3*size(dyads.th1,2));
    phi = nan(numel(ind),3*size(dyads.th1,2));
    f = nan(numel(ind),3*size(dyads.f1,2));

    th(~isnan(ind),:) = [dyads.th1(ind(~isnan(ind)),:),dyads.th2(ind(~isnan(ind)),:)...
        .*dyads.f2(ind(~isnan(ind))),dyads.th3(ind(~isnan(ind)),:)...
        .*dyads.f3(ind(~isnan(ind)))];
    phi(~isnan(ind),:) = [dyads.phi1(ind(~isnan(ind)),:),dyads.phi2(ind(~isnan(ind)),:)...
        .*dyads.f2(ind(~isnan(ind))),dyads.phi3(ind(~isnan(ind)),:)...
        .*dyads.f3(ind(~isnan(ind)))];
    f(~isnan(ind),:) = [dyads.r1(ind(~isnan(ind)),:),dyads.r2(ind(~isnan(ind)),:),dyads.r3(ind(~isnan(ind)),:)];

    npixels = numel(ind);
    nsamples = size(th,2);

    % Project the dyads onto the 2D microscopy plane
    a1 = nan(npixels,nsamples,3);
    a2 = nan(npixels,nsamples,3);
    a2norm = nan(npixels,nsamples,3);
    cosangsqrd = nan(npixels,nsamples);

    % check the cosang between every two BAS fibre populations
    BAS_cosang =nan(npixels,3);

    % project the BAS onto the microscopy plane
    for s = 1:nsamples
            out = projection(th(:,s),phi(:,s),micronorm);
            a1(:,s,:) = out.a1;
            a2(:,s,:) = out.a2;
            ang(:,s,1) =out.ang;
    
            a2norm(:,s,:) = out.a2./sqrt(sum(out.a2 .^ 2, 2));

            % Calc angle difference between normalised a2 and microvect
            cosangsqrd(:,s) = sum(microvect.*squeeze(a2norm(:,s,:)),2).^2;
    end

    ang_min = nanmin(ang);

    % select the index when the smallest angle difference of BAS samples have an angle smaller than 30 degree
    % pixel need to apply the probability selection criteria
    sele_through = find(ang_min < cos(80/180*pi).^2); % larger than 80 degree

    %assign probability
    prob=cosangsqrd;
    prob(sele_through,:) = f(sele_through,:);


    % Record smallest angle between vector and any dyad sample
    [~,indd] = nanmax(prob);
    if size(sele_through,1)~=0
        indd(sele_through) = probability_selection(prob(sele_through,:));
    end

    linearind = sub2ind(size(cosangsqrd),1:size(cosangsqrd,1),indd'); %'
    angg = acos(sqrt(cosangsqrd(linearind)));


    a1 = reshape(a1,[],3);
    a2 = reshape(a2,[],3);

    % Output dyad sample most closely associated with each micro orientation
    selected.a1 = a1(linearind,:);
    selected.a2 = a2(linearind,:);
    selected.ang = angg;
    selected.ind = indd;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function out = projection(th,phi,n)

    % Convert dyad to x y z
    [x,y,z] = sph2cart(phi,pi/2-th,ones(size(th)));
    out = project([x,y,z],n);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function out = project(v,n)

    % Ensure norm is unit
    n = n./sqrt(sum(n .^ 2, 2));

    % Find vector projection
    % i.e. the vector projected onto the normal
    % https://en.wikipedia.org/wiki/Vector_projection
    a1 = sum(v.*n,2).*n;
    % and vector rejection
    % i.e. the vector projected onto the plane
    a2 = v-a1;

    %calculate angle between dyads and a2
    ang = sum((v.*a2),2).^2;

    out.a1 = a1;
    out.a2 = a2;
    out.ang = ang;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function v = load_vector(file)

    x = double(imread([file '_x.tif']));
    [s1,s2] = size(x);
    v = nan(s1,s2,3);
    v(:,:,1) = x;
    clear x
    v(:,:,2) = double(imread([file '_y.tif']));
    v(:,:,3) = double(imread([file '_z.tif']));

    % Set range -1 - 1
    v = v/255;
    v = v*2-1;



end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function c = load_coords(file,mri)


    x = double(imread([file '_x.tif']));
    [s1,s2,s3] = size(mri);

    c = nan(size(x,1),size(x,2),3);
    c(:,:,1) = x./255.*s1;

    clear x
    c(:,:,2) = double(imread([file '_y.tif']))./255.*s2;
    c(:,:,3) = double(imread([file '_z.tif']))./255.*s3;

    % Change from 0 indexing to 1 indexing
    c = c+1;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function index = probability_selection(prob_distribution)

    % cumulative probability distribution, cumprob range from 0-1
    prob_distribution(isnan(prob_distribution))=0;
    prob = prob_distribution./sum(prob_distribution,2);
    cumprob = cumsum(prob,2);

    % random threshold r for selection, index of the first probability larger than r is selected
    r = rand;
    p = r<cumprob;
    p = double(p);
    [~,index] = max(p,[],2);


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function v_min = nanmin(v)
    
    v_min = zeros(size(v, 1), 1);  % Preallocate the result

    for i = 1:size(v, 1)

        tmp = min(v(i, ~isnan(v(i, :))));

        if ~isempty(tmp)
            v_min(i)=tmp;
        end

    end


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [v_max, max_idx] = nanmax(v)
    
    % Initialize v_max with NaN and max_idx with zeros
    v_max = NaN(size(v, 1), 1);
    max_idx = zeros(size(v, 1), 1);

    % Loop through each row
    for i = 1:size(v, 1)

        valid_indices = find(~isnan(v(i, :)));
        valid_values = v(i, valid_indices);

        % Find the maximum value and its index within valid values
        if ~isempty(valid_values)
            [v_max(i), local_idx] = max(valid_values);
            max_idx(i) = valid_indices(local_idx);  % Convert to original index
        else
            max_idx(i) = NaN;  % If all values are NaN, return NaN for index
        end
    end

end