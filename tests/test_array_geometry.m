function tests = test_array_geometry
%TEST_ARRAY_GEOMETRY Basic checks for the planar array geometry.
    tests = functiontests(localfunctions);
end

function testElementCounts(testCase)
    [Tx, Rx, activeTxIndices] = generate_array_geometry();

    verifySize(testCase, Tx, [37 2]);
    verifySize(testCase, Rx, [61 2]);
    verifyEqual(testCase, numel(activeTxIndices), 32);
    verifyEqual(testCase, activeTxIndices, [1:11,14:18,20:24,27:37]);
end

function testCoordinatesAreFinite(testCase)
    [Tx, Rx] = generate_array_geometry();

    verifyTrue(testCase, all(isfinite(Tx(:))));
    verifyTrue(testCase, all(isfinite(Rx(:))));
end
