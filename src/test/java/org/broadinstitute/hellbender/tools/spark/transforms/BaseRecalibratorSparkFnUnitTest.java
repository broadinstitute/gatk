package org.broadinstitute.hellbender.tools.spark.transforms;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import org.broadinstitute.hellbender.utils.recalibration.BaseRecalibrationEngine;
import org.broadinstitute.hellbender.utils.recalibration.RecalibrationArgumentCollection;
import org.broadinstitute.hellbender.utils.recalibration.RecalibrationTables;
import java.util.ArrayList;
import java.util.List;

public class BaseRecalibratorSparkFnUnitTest {

    @DataProvider
    public Object[][] platformUnits() {
        return new Object[][]{{false}, {true}};
    }

    @Test(dataProvider = "platformUnits")
    public void combinesAggregationSeedWithPartitionTable(final boolean sharePlatformUnit) {
        SAMFileHeader header = new SAMFileHeader();
        List<SAMReadGroupRecord> groups = new ArrayList<>();
        for (int i = 0; i < 4; i++) {
            SAMReadGroupRecord group = new SAMReadGroupRecord("RG" + i);
            group.setPlatformUnit(sharePlatformUnit ? "PU" : "PU" + i);
            groups.add(group);
        }
        header.setReadGroups(groups);
        RecalibrationArgumentCollection arguments = new RecalibrationArgumentCollection();
        RecalibrationTables seed = BaseRecalibratorSparkFn.createEmptyRecalibrationTables(arguments, header);
        RecalibrationTables partition = new BaseRecalibrationEngine(arguments, header).getRecalibrationTables();
        RecalibrationTables result = RecalibrationTables.inPlaceCombine(seed, partition);
        Assert.assertEquals(result.getReadGroupTable().getDimensions()[0], groups.size());
    }
}
