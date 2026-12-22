classdef TestCsdSuperResolution < matlab.unittest.TestCase
% Super-resolved CSD (csd.super_resolution, 2026-12-22): lmax 8 from 32 DW
% directions, noise-free tensor phantom, b = 1000 as ISMRM2015.
    methods(TestClassSetup)
        function setup(tc)
            addpath(genpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'src')));
        end
    end
    methods(Test)
        function lmax8IsKeptOnlyWhenAsked(tc)
            nim = phantom(60);
            a = nim_csd(nim, struct('lmax', 8));
            tc.verifyEqual(size(a.fod_sh, 4), 28);          % capped at lmax 6
            b = nim_csd(nim, struct('lmax', 8, 'super_resolution', true));
            tc.verifyEqual(size(b.fod_sh, 4), 45);
            tc.verifyEqual(numel(b.response), 5);
        end
        function singleFibreHasOnePeakOnItsAxis(tc)
            nim = phantom(60);
            b = nim_csd(nim, struct('lmax', 8, 'super_resolution', true));
            tc.verifyEqual(b.npeaks(1,1,1), 1);
            p = squeeze(b.peaks(1,1,1,1,:));
            tc.verifyGreaterThan(abs(p(1)), cosd(3));
        end
        function crossingAt60IsResolvedAtLmax8(tc)
            nim = phantom(60);
            b = nim_csd(nim, struct('lmax', 8, 'super_resolution', true));
            tc.verifyEqual(b.npeaks(3,3,3), 2);
            P = squeeze(b.peaks(3,3,3,1:2,:));
            f1 = [1 0 0]; f2 = [cosd(60) sind(60) 0];
            err = [min(acosd(abs(P*f1'))) min(acosd(abs(P*f2')))];
            tc.verifyLessThan(max(err), 8);   % the 600-point peak grid is ~5 deg apart
        end
    end
end

function nim = phantom(cross_deg)
% 3x3x3: every voxel a single fibre along x except (3,3,3), an equal crossing
% of x and a fibre cross_deg away in the xy plane.
n = 32; i = (0:n-1)'; z = 1-2*(i+.5)/n; phi = i*pi*(3-sqrt(5));
g = [sqrt(1-z.^2).*cos(phi), sqrt(1-z.^2).*sin(phi), z];
bv = 1000; lp = 1.7e-3; lr = 0.2e-3;
sig = @(f) exp(-bv*(lr + (lp-lr)*(g*f').^2));
f2 = [cosd(cross_deg) sind(cross_deg) 0];
s1 = [1; sig([1 0 0])]; sx = [1; 0.5*sig([1 0 0]) + 0.5*sig(f2)];
nim.bval = [0; bv*ones(n,1)]; nim.bvec = [0 0 0; g];
nim.img = repmat(reshape(s1,1,1,1,[]), 3,3,3,1);
nim.img(3,3,3,:) = reshape(sx,1,1,1,[]);
md = (lp+2*lr)/3; fa = sqrt(1.5)*sqrt((lp-md)^2+2*(lr-md)^2)/sqrt(lp^2+2*lr^2);
nim.FA = fa*ones(3,3,3); nim.mask = true(3,3,3);
nim.eval = repmat(reshape([lp lr lr],1,1,1,3), 3,3,3,1);
nim.evec = zeros(3,3,3,3,3); nim.evec(:,:,:,1,1) = 1; nim.evec(:,:,:,2,2) = 1; nim.evec(:,:,:,3,3) = 1;
end
