package org.broadinstitute.hellbender;

import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.hellbender.cmdline.CommandLineProgram;
import org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor;
import org.broadinstitute.hellbender.cmdline.TestProgramGroup;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.ClassIndex;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.lang.reflect.Modifier;
import java.net.URL;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.BiConsumer;

public final class MainTest extends CommandLineProgramTest {

    @Test(expectedExceptions = UserException.class)
    public void testCommandNotFoundThrows(){
        this.runCommandLine(new String[]{"Brain"});
    }

    @CommandLineProgramProperties(
            programGroup = TestProgramGroup.class,
            summary = "OmitFromCommandLine test",
            oneLineSummary = "OmitFromCommandLine test",
            omitFromCommandLine = true)
    public static final class OmitFromCommandLineCLP extends CommandLineProgram {

        public static final int RETURN_VALUE = 1;

        @Override
        protected Object doWork() {
            return RETURN_VALUE;
        }
    }

    private static final class OmitFromCommandLineMain extends Main {
        @Override
        protected List<Class<? extends CommandLineProgram>> getClassList() {
            return Collections.singletonList(OmitFromCommandLineCLP.class);
        }
    }

    @Test
    public void testClpOmitFromCommandLine() {
        final OmitFromCommandLineMain main = new OmitFromCommandLineMain();
        final String clpName = "OmitFromCommandLineCLP";
        // test that the tool can be run from main correctly (returns non-null)
        Assert.assertEquals(main.instanceMain(new String[]{clpName}), OmitFromCommandLineCLP.RETURN_VALUE);
        // test that the usage is not shown if help is printed
        final String usage = captureStderr(() -> main.instanceMain(new String[]{"-h"}));
        Assert.assertFalse(usage.contains(clpName));
    }


    private static final class ExitNotAllowedException extends SecurityException {
        private static final long serialVersionUID = 1L;
        final int status;

        ExitNotAllowedException(int status) {
            this.status = status;
        }
    }

    @Test
    public void testEnsureShortDescriptionsAreShort() {
        // Test each command line tool to ensure that one line summaries don't exceed the maximum allowable length

        final int MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH = picard.cmdline.CommandLineProgram.MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH;

        // Picard tools are validated independently by a similar test in Picard, and also use a CommandLineProgram
        // class from a different package, so bypass tools from that package for this test
        final List<String> packages = (new Main().getPackageList());
        packages.remove("picard");

        processAllCommandLinePrograms(
                packages,
                (Class<?> clazz, CommandLineProgramProperties clProperties) ->
                    {
                        if (clProperties != null) { // some test tools have no properties
                            Assert.assertTrue(
                                    clProperties.oneLineSummary().length() <= MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH,
                                    String.format("One line summary for tool '%s' exceeds allowable length of %d",
                                        clazz.getCanonicalName(),
                                        MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH)
                            );
                        }
                    });
    }

    /**
     * Process each {@code CommandLineProgram}-derived class given a list of packages.
     * @param packageList list of packages to search
     * @param clpClassProcessor function to process each CommandLineProgram class found in {@code packageList} (note
     *                          that the {@code CommandLineProgramProperties} argument may be null)
     */
    public static void processAllCommandLinePrograms(
            final List<String> packageList,
            final BiConsumer<Class<?>, CommandLineProgramProperties> clpClassProcessor) {
        final ClassFinder classFinder = new ClassFinder();
        packageList.forEach(pkg -> classFinder.find(pkg, CommandLineProgram.class));

        for (final Class<?> clazz : classFinder.getClasses()) {
            // No interfaces, synthetic, primitive, local, or abstract classes.
            if (!clazz.isInterface() && !clazz.isSynthetic() && !clazz.isPrimitive() && !clazz.isLocalClass()
                    && !Modifier.isAbstract(clazz.getModifiers())
                    && !clazz.isAnonymousClass() // skip anonymous (test) classes since they don't have annotations
                    && clazz != PicardCommandLineProgramExecutor.class) {
                final CommandLineProgramProperties clpProperties = Main.getProgramProperty(clazz);
                clpClassProcessor.accept(clazz, clpProperties);
            }
        }
    }

    @Test
    public void testVersion(){
        //assert that --version doesn't crash.
        Assert.assertNull(new Main().instanceMain(new String[]{"--version"}));
    }

    private static URL codeSource(final Class<?> clazz) {
        return clazz.getProtectionDomain().getCodeSource().getLocation();
    }

    @Test
    public void testCommandLineProgramIndexMatchesClasspathScan() {
        final List<String> packages = new Main().getPackageList();
        final List<String> index = ClassIndex.read(Main.class, Main.COMMAND_LINE_PROGRAM_INDEX, packages);
        Assert.assertNotNull(index, "no command line program index on the classpath: run the gradle task generateClassIndexes");

        // the scan also finds the test programs on the test classpath, which the index, written from the main classes, does not hold
        final Set<URL> mainCodeSources = Set.of(codeSource(Main.class), codeSource(picard.cmdline.CommandLineProgram.class));
        final List<String> scanned = new ArrayList<>();
        new TreeMap<>(Main.findCommandLinePrograms(packages, Collections.emptyList())).forEach((simpleName, clazz) -> {
            if (mainCodeSources.contains(codeSource(clazz))) {
                scanned.add(simpleName + "\t" + clazz.getName());
            }
        });
        Assert.assertEquals(index, scanned);
    }

    @Test
    public void testFindIndexedCommandLineProgram() {
        final List<String> packages = new Main().getPackageList();
        Assert.assertEquals(Main.findIndexedCommandLineProgram(packages, "PrintReads"), org.broadinstitute.hellbender.tools.PrintReads.class);
        Assert.assertEquals(Main.findIndexedCommandLineProgram(packages, "SortSam"), picard.sam.SortSam.class);
        Assert.assertNull(Main.findIndexedCommandLineProgram(packages, "Brain"));
        // a prefix of a program name is not a program
        Assert.assertNull(Main.findIndexedCommandLineProgram(packages, "PrintRead"));
        // the index was written for the default packages only
        Assert.assertNull(Main.findIndexedCommandLineProgram(Collections.singletonList("org.broadinstitute.hellbender"), "PrintReads"));
    }

    @Test
    public void testIndexedProgramIsTheScannedProgram() {
        final List<String> packages = new Main().getPackageList();
        // with no class list, Main takes the tool from the index; a class list makes it scan
        final List<Class<? extends CommandLineProgram>> classList = Collections.singletonList(OmitFromCommandLineCLP.class);

        final CommandLineProgram indexedGatkTool = new Main().setupConfigAndExtractProgram(new String[]{"PrintReads"}, packages, Collections.emptyList(), "");
        final CommandLineProgram scannedGatkTool = new Main().setupConfigAndExtractProgram(new String[]{"PrintReads"}, packages, classList, "");
        Assert.assertEquals(indexedGatkTool.getClass(), org.broadinstitute.hellbender.tools.PrintReads.class);
        Assert.assertEquals(scannedGatkTool.getClass(), indexedGatkTool.getClass());

        final CommandLineProgram indexedPicardTool = new Main().setupConfigAndExtractProgram(new String[]{"SortSam"}, packages, Collections.emptyList(), "");
        Assert.assertEquals(indexedPicardTool.getClass(), PicardCommandLineProgramExecutor.class);
    }

    @Test
    public void testHelpAndVersionDoNotReturnAProgram() {
        final List<String> packages = new Main().getPackageList();
        Assert.assertNull(new Main().setupConfigAndExtractProgram(new String[]{"PrintReads", "--version"}, packages, Collections.emptyList(), ""));
        Assert.assertNull(new Main().setupConfigAndExtractProgram(new String[]{"--help"}, packages, Collections.emptyList(), ""));
    }
}
