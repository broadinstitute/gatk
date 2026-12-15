package org.broadinstitute.hellbender.utils;

import org.broadinstitute.hellbender.GATKBaseTest;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

public final class ClassIndexUnitTest extends GATKBaseTest {

    private static InputStream stream(final String text) {
        return new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8));
    }

    @Test
    public void testWriteThenRead() throws IOException {
        final Path root = createTempDir("classIndex").toPath();
        final List<String> packages = Arrays.asList("org.broadinstitute.hellbender", "picard");
        final List<String> entries = Arrays.asList("PrintReads\torg.broadinstitute.hellbender.tools.PrintReads", "SortSam\tpicard.sam.SortSam");
        ClassIndex.write(root, ClassIndex.class, "index.tsv", packages, entries);

        final Path index = root.resolve("org/broadinstitute/hellbender/utils/index.tsv");
        Assert.assertEquals(Files.readAllLines(index), Arrays.asList(
                "#packages\torg.broadinstitute.hellbender,picard",
                "PrintReads\torg.broadinstitute.hellbender.tools.PrintReads",
                "SortSam\tpicard.sam.SortSam"));
        try (final InputStream in = Files.newInputStream(index)) {
            Assert.assertEquals(ClassIndex.read(in, packages), entries);
        }
    }

    @Test
    public void testReadOnlyForTheSamePackages() throws IOException {
        final String index = "#packages\thtsjdk.variant,htsjdk.tribble\nhtsjdk.variant.vcf.VCFCodec\n";
        Assert.assertEquals(ClassIndex.read(stream(index), Arrays.asList("htsjdk.variant", "htsjdk.tribble")),
                Collections.singletonList("htsjdk.variant.vcf.VCFCodec"));
        Assert.assertNull(ClassIndex.read(stream(index), Collections.singletonList("htsjdk.variant")));
        Assert.assertNull(ClassIndex.read(stream(index), Arrays.asList("htsjdk.tribble", "htsjdk.variant")));
        Assert.assertNull(ClassIndex.read(stream(""), Collections.singletonList("htsjdk.variant")));
        // no such resource
        Assert.assertNull(ClassIndex.read(ClassIndex.class, "no-such-index.tsv", Collections.singletonList("htsjdk.variant")));
    }

    @Test
    public void testLoad() {
        Assert.assertEquals(ClassIndex.load("org.broadinstitute.hellbender.utils.ClassIndex"), ClassIndex.class);
        // a stale entry
        Assert.assertNull(ClassIndex.load("org.broadinstitute.hellbender.utils.NoSuchClass"));
    }
}
