function [ p ] = rmar1PrecisionProfile( action, p, varargin )

% function [ p ] = rmar1PrecisionProfile( action, p, varargin )
% Purpose: Initializes, updates, and prints passive precision and work
%          counters for the recursive RMAR1 algorithm.
% Created:     2026.09.16
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% init:   p = rmar1PrecisionProfile('init',hierarchy)
% smooth: p = rmar1PrecisionProfile('smooth',p,index,'pre'/'post',info,seconds)
% print:  rmar1PrecisionProfile('print',p)

switch action
    case 'init'
        hierarchy = p;
        s = struct( 'calls', 0, 'requested', 0, 'accepted', 0, 'attempts', 0, ...
            'rejected', 0, 'short_calls', 0, 'missing_steps', 0, 'seconds', 0, ...
            'stop_messages', {{}} );
        row = struct( 'level', 0, 'calls', 0, 'attempts', 0, 'rejected', 0, ...
            'recursive_accepted', 0, 'taylor_accepted', 0, 'failed_calls', 0, 'precision_stops', 0, ...
            'coarse_criterion_stops', 0, ...
            'child_failed_attempts', 0, 'parent_ar_attempts', 0, 'parent_ar_rejected', 0, ...
            'arc_iterations', 0, 'arc_accepted', 0, 'arc_rejected', 0, ...
            'arc_hessian_calls', 0, 'arc_seconds', 0, ...
            'rar1_iterations', 0, 'rar1_accepted', 0, 'rar1_rejected', 0, 'rar1_seconds', 0, ...
            'inclusive_seconds', 0, 'self_seconds', 0, 'pre', s, 'post', s );
        p = repmat( row, 1, numel( hierarchy ) );
        for j = 1:numel( p )
            p( j ).level = hierarchy( j ).lev;
        end
    case 'smooth'
        j = varargin{1};
        phase = varargin{2};
        info = varargin{3};
        seconds = varargin{4};
        s = p( j ).( phase );
        s.calls = s.calls+1;
        s.requested = s.requested+info.target_accepted_steps;
        s.accepted = s.accepted+info.accepted_steps;
        s.attempts = s.attempts+info.total_attempts;
        s.rejected = s.rejected+info.rejected_steps;
        missing = max( 0, info.target_accepted_steps-info.accepted_steps );
        s.missing_steps = s.missing_steps+missing;
        s.short_calls = s.short_calls+( missing>0 );
        s.seconds = s.seconds+seconds;
        if missing>0 && ~any( strcmp( s.stop_messages, info.stop_message ) )
            s.stop_messages{end+1} = info.stop_message;
        end
        p( j ).( phase ) = s;
    case 'print'
        % Accounting identities catch lost counters during recursive returns.
        for j = 1:numel( p )
            q = p( j );
            assert( q.self_seconds >= 0 && q.inclusive_seconds >= q.self_seconds, ...
                'RMAR1Profile:Timing', 'Invalid time accounting on level %d.', q.level );
            if j>1
                % A certified exit after presmoothing completes a call
                % without performing a recursive or Taylor correction.
                criterion_stops = 0;
                if isfield( q, 'coarse_criterion_stops' )
                    criterion_stops = q.coarse_criterion_stops;
                end
                assert( q.attempts == q.rejected+q.recursive_accepted+q.taylor_accepted+q.precision_stops && ...
                    q.calls == q.failed_calls+q.recursive_accepted+q.taylor_accepted+q.precision_stops+criterion_stops, ...
                    'RMAR1Profile:Corrections', 'Inconsistent correction counters on level %d.', q.level );
            end
            for name = {'pre', 'post'}
                s = q.( name{1} );
                assert( s.attempts == s.accepted+s.rejected && ...
                    s.requested == s.accepted+s.missing_steps, ...
                    'RMAR1Profile:Smoothing', 'Inconsistent smoothing counters on level %d.', q.level );
            end
        end
        fprintf( '\nPrecision-limited corrections (neither accepted nor rejected):\n' );
        for j = numel( p ):-1:2
            fprintf( '  level %d: %d\n', p( j ).level, p( j ).precision_stops );
        end
        assert( p( 1 ).arc_iterations == p( 1 ).arc_accepted+p( 1 ).arc_rejected, ...
            'RMAR1Profile:ARC', 'Inconsistent ARC counters.' );
        if isfield( p, 'rar1_iterations' )
            assert( p( 1 ).rar1_iterations == p( 1 ).rar1_accepted+p( 1 ).rar1_rejected, ...
                'RMAR1Profile:RAR1', 'Inconsistent coarsest RAR1 counters.' );
        end
        fprintf( '\nRMAR1 work by level (all calls, including work later rejected):\n' );
        fprintf( ' lev  calls  attempts rejects  rec_acc Tay_acc failed  self_s    pre_s   post_s  bottom_s\n' );
        for j = numel( p ):-1:1
            q = p( j );
            bottom_seconds = q.arc_seconds;
            if isfield( q, 'rar1_seconds' )
                bottom_seconds = bottom_seconds+q.rar1_seconds;
            end
            fprintf( '%4d %6d %9d %7d %8d %7d %6d %9.3f %8.3f %8.3f %8.3f\n', ...
                q.level, q.calls, q.attempts, q.rejected, q.recursive_accepted, ...
                q.taylor_accepted, q.failed_calls, q.self_seconds, ...
                q.pre.seconds, q.post.seconds, bottom_seconds );
        end
        fprintf( 'self_s excludes child calls; pre_s/post_s/bottom_s are INCLUDED in self_s.\n' );
        fprintf( 'attempts/rejects count level corrections, separately from smoother and bottom solver attempts.\n' );
        fprintf( '\nAccepted smoothing steps (acc/target), attempts and incomplete calls:\n' );
        fprintf( ' lev phase calls       acc/target   attempts rejects short_calls missing\n' );
        for j = numel( p ):-1:1
            for name = {'pre', 'post'}
                phase = name{1};
                s = p( j ).( phase );
                fprintf( '%4d %5s %5d %9d/%-9d %8d %7d %11d %7d\n', ...
                    p( j ).level, phase, s.calls, s.accepted, s.requested, ...
                    s.attempts, s.rejected, s.short_calls, s.missing_steps );
                for k = 1:numel( s.stop_messages )
                    fprintf( '     early stop: %s\n', s.stop_messages{k} );
                end
            end
        end
        fprintf( '\nCoarsest calls (all solvers): %d.\n', p( 1 ).calls );
        fprintf( 'Coarsest ARC: iterations %d, accepted %d, rejected %d, Hessian calls %d.\n', ...
            p( 1 ).arc_iterations, p( 1 ).arc_accepted, p( 1 ).arc_rejected, p( 1 ).arc_hessian_calls );
        if isfield( p, 'rar1_iterations' )
            fprintf( 'Coarsest RAR1: iterations %d, accepted %d, rejected %d, seconds %.3f.\n', ...
                p( 1 ).rar1_iterations, p( 1 ).rar1_accepted, p( 1 ).rar1_rejected, p( 1 ).rar1_seconds );
        end
        fprintf( 'Finest parent AR: attempts %d, rejected %d.\n', ...
            p( end ).parent_ar_attempts, p( end ).parent_ar_rejected );
    otherwise
        error( 'RMAR1Profile:Action', 'Unknown profiling action: %s', action );
end
end
