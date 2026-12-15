package org.broadinstitute.hellbender.utils;

import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLinePluginDescriptor;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKAnnotationPluginDescriptor;
import org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.stream.Collectors;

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

    @DataProvider
    public Object[][] pluginDescriptors() {
        return new Object[][] {
                { new GATKReadFilterPluginDescriptor(Collections.emptyList()) },
                { new GATKAnnotationPluginDescriptor(Collections.emptyList(), Collections.emptyList()) }
        };
    }

    @Test(dataProvider = "pluginDescriptors")
    public void testPluginIndexMatchesPackageScan(final CommandLinePluginDescriptor<?> descriptor) {
        final List<Class<?>> indexed = ClassIndex.readPluginClasses(descriptor);
        Assert.assertNotNull(indexed);
        Assert.assertEquals(descriptor.getPluginClasses(), indexed);

        // the scan the command line parser runs without the index; the test classpath adds test plugins, so keep main classes
        final ClassFinder finder = new ClassFinder();
        descriptor.getPackageNames().forEach(p -> finder.find(p, descriptor.getPluginBaseClass()));
        final URL mainClasses = descriptor.getClass().getProtectionDomain().getCodeSource().getLocation();
        final List<Class<?>> scanned = finder.getClasses().stream()
                .filter(c -> c.getProtectionDomain().getCodeSource().getLocation().equals(mainClasses))
                .collect(Collectors.toList());
        Assert.assertEquals(indexed, scanned);
        Assert.assertTrue(indexed.size() > 50, "only " + indexed.size() + " plugin classes");
    }

    @Test
    public void testPluginIndexIsOnlyForTheIndexedDescriptor() {
        // a subclass may name other packages, so it scans
        Assert.assertNull(ClassIndex.readPluginClasses(new GATKReadFilterPluginDescriptor(Collections.emptyList()) {}));
    }
}
